#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
enrich_local.py -- local GO + KEGG functional enrichment of CopraRNA target
predictions. Replaces the legacy DAVID webservice endpoint
(david-d.ncifcrf.gov, which no longer resolves; DAVID itself moved to
davidbioinformatics.nih.gov and remains maintained) as the enrichment
engine of CopraRNA.

Two independent, non-fatal sources:

  GO    Annotations from the NCBI gene2go file (https://ftp.ncbi.nlm.nih.gov/
        gene/DATA/gene2go.gz), filtered to the taxon of the organism of
        interest (OOI). The file (~1.4 GB) is downloaded once into the cache
        directory and reused for later runs.

  KEGG  Organism-specific pathways from the KEGG REST API
        (https://rest.kegg.jp): Entrez GeneID -> KEGG gene via the
        database-to-database conversion conv/<org>/ncbi-geneid, gene ->
        pathway via link/pathway/<org>, pathway names via
        list/pathway/<org>. The KEGG organism code is resolved from the NCBI
        taxid of the OOI (strain taxid first, then species taxid) and is only
        used when that KEGG organism actually covers the background genes
        (>= 50% of the background Entrez GeneIDs must convert); otherwise
        KEGG enrichment is skipped with a notice.

Statistics: one-sided hypergeometric test (enrichment of a term among the
top predictions compared against the background) with Benjamini-Hochberg FDR
correction, implemented in pure Python (no scipy dependency). A term is
reported when it contains at least --min-genes input genes and its BH
q-value is <= --max-q.

Modes
-----
main (default):
    enrich_local.py CopraRNA_result_all.csv TOP_N [--cache-dir DIR]

    Background: all Entrez GeneIDs of the OOI column (first genome column) of
    CopraRNA_result_all.csv, i.e. the best-hit homolog per prediction.
    Input:    the first TOP_N entries (deduplicated, file order).
    Writes:   enrichment_GO.tsv and enrichment_KEGG.tsv in the current
    directory (header-only files when a source is unavailable/not significant).

aux:
    enrich_local.py intarna_websrv_table_ncbi.csv TOP_N --aux \
        --ooi ACCESSION [--cache-dir DIR] [--out aux_table.csv]

    Background/input: Entrez GeneID column (field 38) of the single-organism
    IntaRNA table (already sorted by p-value); input = first TOP_N rows.
    Writes the auxiliary enrichment table: one row per predicted target of
    the OOI that falls into an enriched GO/KEGG term, with the term names in
    the functional_terms column.

Each source is independent and non-fatal: a missing cache, an organism not
present in KEGG, a network failure or a taxon without GO annotations only
disables that source; the other one still runs and the script exits 0.
"""

import argparse
import csv
import gzip
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

KEGG_REST = "https://rest.kegg.jp"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GENE2GO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz"
GENE2GO_FILENAME = "gene2go.gz"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CACHE_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data_cache"))

USER_AGENT = "CopraRNA-enrich/1.0"
GENEID_RE = re.compile(r"GeneID:(\d+)")

# only report a KEGG organism when at least this fraction of the background
# Entrez GeneIDs converts to KEGG genes (guards against using a KEGG genome
# of the right species but a different strain/annotation)
MIN_KEGG_COVERAGE = 0.5

# maximum number of KEGG genome candidates to test with the coverage gate
MAX_KEGG_CANDIDATES = 25

AUX_MODE = False


def log(msg):
    """Progress messages: stderr in aux mode (stdout carries the table),
    stdout otherwise."""
    print(msg, file=sys.stderr if AUX_MODE else sys.stdout)


# --------------------------------------------------------------------------
# HTTP helpers
# --------------------------------------------------------------------------

class HttpError(RuntimeError):
    """HTTP-level failure carrying the status code (not retried)."""

    def __init__(self, url, code):
        super(HttpError, self).__init__("HTTP %d for %s" % (code, url))
        self.code = code


def http_get(url, timeout=90, retries=3):
    last = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise HttpError(url, 404)  # e.g. KEGG: taxid unknown
            last = exc
            if attempt < retries:
                time.sleep(2 * attempt)
        except Exception as exc:  # network/HTTP errors are retried, then raised
            last = exc
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError("request failed: %s (%s)" % (url, last))


# --------------------------------------------------------------------------
# NCBI taxonomy lookups
# --------------------------------------------------------------------------

def resolve_taxid(accession):
    """RefSeq/GenBank accession -> (taxid, organism name) via NCBI esummary."""
    url = "%s/esummary.fcgi?db=nuccore&id=%s&retmode=json" % (EUTILS, accession)
    payload = json.loads(http_get(url))
    result = payload.get("result", {})
    uids = result.get("uids", [])
    if not uids:
        raise RuntimeError("no NCBI record for accession %s" % accession)
    rec = result[uids[0]]
    taxid = str(rec.get("taxid", ""))
    if not taxid:
        raise RuntimeError("no taxid for accession %s" % accession)
    return taxid, rec.get("organism", accession)


def species_taxid_of(taxid):
    """Species-level taxid of a strain taxid via NCBI taxonomy LineageEx."""
    xml = http_get("%s/efetch.fcgi?db=taxonomy&id=%s&retmode=xml" % (EUTILS, taxid))
    root = ET.fromstring(xml)
    for lineage_taxon in root.iter("Taxon"):
        if lineage_taxon.findtext("Rank") == "species":
            return lineage_taxon.findtext("TaxId")
    return None


# --------------------------------------------------------------------------
# KEGG helpers
# --------------------------------------------------------------------------

def kegg_genome_candidates(taxid, sp_taxid):
    """KEGG organisms for a taxid: strain taxid first, species taxid as
    fallback. Returns [(code, organism_name), ...] (deduplicated, ordered)."""
    candidates = []
    seen = set()
    for t in (taxid, sp_taxid):
        if not t:
            continue
        try:
            text = http_get("%s/list/genome/%s" % (KEGG_REST, t))
        except HttpError as exc:
            if exc.code == 404:
                continue  # taxid not known to KEGG; try the species level
            raise
        found = 0
        for line in text.strip().splitlines():
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            m = re.match(r"([a-z0-9]+);\s*(.*)", parts[1].strip())
            if not m:
                continue
            code, name = m.group(1), m.group(2).strip()
            if code not in seen:
                seen.add(code)
                candidates.append((code, name))
                found += 1
        if found:
            break  # strain-level hit found; do not fall through to species
    return candidates


def kegg_entrez_mapping(org_code):
    """Full Entrez GeneID -> KEGG gene map for one KEGG organism.

    Uses the database-to-database conversion (a single request for the whole
    organism); the entry-list form of conv is limited to a handful of IDs.
    """
    text = http_get("%s/conv/%s/ncbi-geneid" % (KEGG_REST, org_code), timeout=300)
    mapping = {}
    for line in text.strip().splitlines():
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        m = re.match(r"ncbi-geneid:(\d+)", parts[0])
        if m:
            mapping[m.group(1)] = parts[1]
    return mapping


def _name_key(name):
    name = re.sub(r"\(.*?\)", "", name.lower())
    return re.sub(r"[^a-z0-9 ]", " ", name).strip()


def select_kegg_organism(candidates, background, ooi_name):
    """Pick the KEGG organism that covers the background genes.

    Candidates whose KEGG name matches the NCBI organism name are tested
    first and accepted immediately when they cover the background; otherwise
    the best-covering candidate is returned. Returns (code, name, mapping)
    or None when no candidate reaches MIN_KEGG_COVERAGE.
    """
    ooi_key = _name_key(ooi_name)
    ordered = sorted(
        candidates,
        key=lambda c: (0 if _name_key(c[1]) == ooi_key else 1, c[0]),
    )
    best = None
    tested = 0
    for code, name in ordered:
        if tested >= MAX_KEGG_CANDIDATES:
            log("KEGG: too many candidate genomes (%d); testing only %d"
                % (len(ordered), tested))
            break
        tested += 1
        try:
            mapping = kegg_entrez_mapping(code)
        except RuntimeError as exc:
            log("KEGG: conversion failed for '%s' (%s); trying next candidate"
                % (code, exc))
            continue
        if not mapping:
            continue
        covered = len(set(background) & set(mapping))
        coverage = covered / float(len(background)) if background else 0.0
        if _name_key(name) == ooi_key and coverage >= MIN_KEGG_COVERAGE:
            return code, name, mapping
        if coverage >= MIN_KEGG_COVERAGE and (best is None or coverage > best[3]):
            best = (code, name, mapping, coverage)
    if best:
        return best[0], best[1], best[2]
    return None


def kegg_pathway_data(org_code):
    """Returns (gene -> set of pathway ids, {pathway id: name}) for one
    KEGG organism."""
    gene2path = {}
    links = http_get("%s/link/pathway/%s" % (KEGG_REST, org_code), timeout=180)
    for line in links.strip().splitlines():
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        gene = parts[0].strip()
        m = re.match(r"path:(\S+)", parts[1].strip())
        if gene and m:
            gene2path.setdefault(gene, set()).add(m.group(1))
    pathway_names = {}
    listing = http_get("%s/list/pathway/%s" % (KEGG_REST, org_code))
    for line in listing.strip().splitlines():
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        pid, name = parts[0].strip(), parts[1].strip()
        # drop the " - <organism name>" suffix for readability
        name = name.split(" - ")[0].strip()
        pathway_names[pid] = name or pid
    return gene2path, pathway_names


# --------------------------------------------------------------------------
# GO (gene2go) helpers
# --------------------------------------------------------------------------

def ensure_gene2go(cache_dir):
    """Return path to a cached gene2go.gz, downloading it once if absent."""
    path = os.path.join(cache_dir, GENE2GO_FILENAME)
    if os.path.isfile(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(cache_dir, exist_ok=True)
    tmp = path + ".part"
    log("GO: downloading %s (~1.4 GB, one time) ..." % GENE2GO_URL)
    try:
        req = urllib.request.Request(GENE2GO_URL, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=600) as resp, open(tmp, "wb") as out:
            downloaded = 0
            next_report = 100 * 1024 * 1024
            while True:
                chunk = resp.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
                downloaded += len(chunk)
                if downloaded >= next_report:
                    log("GO: %.0f MB downloaded" % (downloaded / 1e6))
                    next_report += 100 * 1024 * 1024
        os.replace(tmp, path)
    except Exception as exc:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass
        raise RuntimeError("gene2go download failed: %s" % exc)
    log("GO: cached to %s" % path)
    return path


def load_gene2go(path, taxid):
    """Stream gene2go.gz once and keep only the rows of the given taxon.

    Returns ({entrez: set(GO ids)}, {go id: term name}).
    """
    gene2go = {}
    term_names = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6 or fields[0] != taxid:
                continue
            if fields[4].strip() == "NOT":  # skip negative annotations
                continue
            gene2go.setdefault(fields[1], set()).add(fields[2])
            term_names.setdefault(fields[2], fields[5])
    return gene2go, term_names


# --------------------------------------------------------------------------
# statistics
# --------------------------------------------------------------------------

def _log_comb(n, k):
    if k < 0 or k > n:
        return -math.inf
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, N, n, K):
    """P(X >= k): drawing K items from a population of N that contains n
    'successes', probability of at least k successes."""
    if N <= 0 or K <= 0 or n <= 0:
        return 1.0
    if k <= 0:
        return 1.0
    hi = min(n, K)
    if k > hi:
        return 0.0
    log_denom = _log_comb(N, K)
    logs = []
    for i in range(k, hi + 1):
        lp = _log_comb(n, i) + _log_comb(N - n, K - i) - log_denom
        if lp > -math.inf:
            logs.append(lp)
    if not logs:
        return 0.0
    m = max(logs)
    total = m + math.log(sum(math.exp(lp - m) for lp in logs))
    return min(1.0, math.exp(total))


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjusted q-values (same order as input)."""
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvalues[i])
    qvals = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvalues[i] * m / rank)
        qvals[i] = prev
    return qvals


def run_enrichment(term_gene_sets, background, input_genes, min_genes, max_q):
    """Hypergeometric enrichment + BH correction for one source.

    term_gene_sets: {term_id: set of genes} restricted to background genes.
    background/input: ordered, deduplicated gene lists.
    Returns (rows, N_annotated, K_annotated) where rows contain only terms
    with >= min_genes input genes and q-value <= max_q, sorted by q-value.
    """
    annotated = set()
    for genes in term_gene_sets.values():
        annotated |= genes
    bg = [g for g in background if g in annotated]
    inp = [g for g in input_genes if g in annotated]
    N, K = len(bg), len(inp)
    if N == 0 or K == 0:
        return [], N, K
    bg_set, inp_set = set(bg), set(inp)

    all_terms = []
    for term_id, genes in term_gene_sets.items():
        term_bg = genes & bg_set
        n = len(term_bg)
        if n == 0:
            continue
        in_term = sorted(genes & inp_set)
        k = len(in_term)
        p = hypergeom_sf(k, N, n, K)
        all_terms.append((term_id, n, k, p, in_term))

    qvals = bh_adjust([t[3] for t in all_terms])
    rows = []
    for (term_id, n, k, p, in_term), q in zip(all_terms, qvals):
        if k < min_genes or q > max_q:
            continue
        fold = (k / float(K)) / (n / float(N)) if n and K else 0.0
        rows.append({
            "term_id": term_id,
            "n": n,
            "k": k,
            "p": p,
            "q": q,
            "fold": fold,
            "genes": in_term,
        })
    rows.sort(key=lambda r: (r["q"], r["p"]))
    return rows, N, K


# --------------------------------------------------------------------------
# input parsing
# --------------------------------------------------------------------------

def dedupe_keep_order(genes):
    seen = set()
    out = []
    for g in genes:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def parse_result_csv(path):
    """CopraRNA_result_all.csv -> (ooi_accession, [entrez per OOI hit]).

    The OOI column is the first genome column (field 3); cells look like
    'locus_tag(gene_name|...|GeneID:12345)' and may be empty.
    """
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split(",")
        if len(header) < 3:
            raise RuntimeError("unexpected CopraRNA result header: %s" % header)
        ooi = header[2].strip()
        entrez = []
        for line in fh:
            fields = line.rstrip("\n").split(",")
            if len(fields) < 3:
                continue
            m = GENEID_RE.search(fields[2])
            if m:
                entrez.append(m.group(1))
    return ooi, entrez


def parse_aux_table(path):
    """intarna_websrv_table_ncbi.csv -> [(fields, entrez)] for rows with a
    GeneID.

    ';'-separated single-organism IntaRNA table (already sorted by p-value);
    field 38 (1-based) carries the Entrez GeneID, appended by
    add_GI_genename_annotation_intarna.pl. The two header lines and rows
    without a GeneID are skipped.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split(";")
            if len(fields) < 38:
                continue  # header lines
            gid = fields[37].strip()
            if not gid.isdigit():
                continue  # no GeneID (locus tag not in the RefSeq records)
            rows.append((fields, gid))
    return rows


# --------------------------------------------------------------------------
# output
# --------------------------------------------------------------------------

TSV_HEADER = [
    "source", "term_id", "term_name", "input_genes_in_term",
    "term_background_genes", "background_total", "input_total",
    "p_value", "q_value", "fold_enrichment", "entrez_gene_ids",
]


def write_enrichment_tsv(path, source, rows, term_names, N, K):
    if AUX_MODE:
        return  # aux mode must not clobber the main-mode enrichment TSVs
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(TSV_HEADER)
        for r in rows:
            writer.writerow([
                source,
                r["term_id"],
                term_names.get(r["term_id"], r["term_id"]),
                r["k"],
                r["n"],
                N,
                K,
                "%.6g" % r["p"],
                "%.6g" % r["q"],
                "%.3f" % r["fold"],
                ",".join(r["genes"]),
            ])


def write_aux_table(fh, rows):
    """rows: [(fields, gene_id, [term names])] -> aux_table.csv format."""
    writer = csv.writer(fh, lineterminator="\n")
    writer.writerow([
        "locus_tag", "start_tar", "stop_tar", "start_query", "stop_query",
        "energy", "p-value", "gene_name", "gene_id", "annotation",
        "functional_terms",
    ])
    for fields, _gid, terms in rows:
        writer.writerow([
            fields[0], fields[8], fields[9], fields[10], fields[11],
            fields[14], fields[35], fields[36], fields[37], fields[38],
            " ".join(terms),
        ])


# --------------------------------------------------------------------------
# source runners (each independent and non-fatal)
# --------------------------------------------------------------------------

def run_go(background, input_genes, taxid, cache_dir, min_genes, max_q):
    """Returns (rows, term_names, N, K) or raises; caller decides fatality."""
    cache = ensure_gene2go(cache_dir)
    gene2go, term_names = load_gene2go(cache, taxid)
    if not gene2go:
        log("GO: no gene2go annotations for taxid %s - GO enrichment skipped"
            % taxid)
        write_enrichment_tsv("enrichment_GO.tsv", "GO", [], term_names, 0, 0)
        return [], term_names, 0, 0
    term_sets = {}
    for gene, gos in gene2go.items():
        for go in gos:
            term_sets.setdefault(go, set()).add(gene)
    rows, N, K = run_enrichment(term_sets, background, input_genes,
                                min_genes, max_q)
    for r in rows:
        r["name"] = term_names.get(r["term_id"], r["term_id"])
    write_enrichment_tsv("enrichment_GO.tsv", "GO", rows, term_names, N, K)
    log("GO: %d annotated background genes, %d annotated input genes, "
        "%d significant terms" % (N, K, len(rows)))
    return rows, term_names, N, K


def run_kegg(background, input_genes, taxid, ooi_name, min_genes, max_q):
    """Returns (rows, term_names, N, K) or raises; caller decides fatality."""
    candidates = kegg_genome_candidates(taxid, species_taxid_of(taxid))
    if not candidates:
        log("KEGG: organism of interest (taxid %s) not found in KEGG - "
            "KEGG enrichment skipped" % taxid)
        write_enrichment_tsv("enrichment_KEGG.tsv", "KEGG", [], {}, 0, 0)
        return [], {}, 0, 0
    selected = select_kegg_organism(candidates, background, ooi_name)
    if selected is None:
        log("KEGG: no KEGG genome covers the background genes "
            "(<%d%% conversion) - KEGG enrichment skipped"
            % int(MIN_KEGG_COVERAGE * 100))
        write_enrichment_tsv("enrichment_KEGG.tsv", "KEGG", [], {}, 0, 0)
        return [], {}, 0, 0
    org_code, org_name, mapping = selected
    log("KEGG: using organism '%s' (%s)" % (org_name, org_code))

    gene2path, pathway_names = kegg_pathway_data(org_code)
    # map background/input Entrez GeneIDs to KEGG genes
    term_sets = {}
    bg_kegg = set()
    for gene in background:
        kgene = mapping.get(gene)
        if not kgene:
            continue
        bg_kegg.add(kgene)
        for pid in gene2path.get(kgene, ()):
            term_sets.setdefault(pid, set()).add(kgene)
    if not bg_kegg:
        log("KEGG: no background gene maps to a KEGG gene of '%s' - "
            "KEGG enrichment skipped" % org_code)
        write_enrichment_tsv("enrichment_KEGG.tsv", "KEGG", [],
                             pathway_names, 0, 0)
        return [], pathway_names, 0, 0
    rows, N, K = run_enrichment(
        {pid: genes for pid, genes in term_sets.items() if genes & bg_kegg},
        sorted(bg_kegg),
        [mapping[g] for g in input_genes if g in mapping],
        min_genes, max_q,
    )
    # report Entrez GeneIDs (not KEGG gene ids) so the aux table and the
    # heatmap can match genes against the CopraRNA result table
    kegg_to_entrez = {v: k for k, v in mapping.items()}
    for r in rows:
        r["name"] = pathway_names.get(r["term_id"], r["term_id"])
        r["genes"] = [kegg_to_entrez.get(g, g) for g in r["genes"]]
    write_enrichment_tsv("enrichment_KEGG.tsv", "KEGG", rows, pathway_names,
                         N, K)
    log("KEGG: %d annotated background genes, %d annotated input genes, "
        "%d significant terms" % (N, K, len(rows)))
    return rows, pathway_names, N, K


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main(argv=None):
    global AUX_MODE
    ap = argparse.ArgumentParser(
        description="Local GO/KEGG functional enrichment for CopraRNA "
                    "predictions (replaces the legacy DAVID webservice).")
    ap.add_argument("result",
                    help="CopraRNA_result_all.csv (main mode) or "
                         "intarna_websrv_table_ncbi.csv (--aux mode)")
    ap.add_argument("top_n", type=int,
                    help="number of top predictions to enrich (the -enrich "
                         "parameter of CopraRNA)")
    ap.add_argument("--aux", action="store_true",
                    help="auxiliary enrichment mode (single-organism IntaRNA "
                         "table in, aux_table.csv out)")
    ap.add_argument("--ooi",
                    help="RefSeq accession of the organism of interest "
                         "(required in --aux mode)")
    ap.add_argument("--out", help="aux table output file (default: stdout)")
    ap.add_argument("--cache-dir", default=DEFAULT_CACHE_DIR,
                    help="directory for the cached gene2go.gz (default: "
                         "%s)" % DEFAULT_CACHE_DIR)
    ap.add_argument("--min-genes", type=int, default=2,
                    help="minimum number of input genes a term must contain "
                         "(default: 2)")
    ap.add_argument("--max-q", type=float, default=0.05,
                    help="maximum BH q-value for a reported term "
                         "(default: 0.05)")
    ap.add_argument("--no-go", action="store_true", help="skip GO enrichment")
    ap.add_argument("--no-kegg", action="store_true",
                    help="skip KEGG enrichment")
    args = ap.parse_args(argv)

    if not os.path.isfile(args.result):
        ap.error("input file not found: %s" % args.result)
    if args.aux and not args.ooi:
        ap.error("--ooi ACCESSION is required in --aux mode")
    if args.top_n < 1:
        ap.error("top_n must be >= 1")
    AUX_MODE = args.aux

    # --- collect background/input gene lists ------------------------------
    if args.aux:
        table_rows = parse_aux_table(args.result)
        ooi = args.ooi
        background = dedupe_keep_order(g for _f, g in table_rows if g)
        input_genes = dedupe_keep_order(
            g for _f, g in table_rows[:args.top_n] if g)
        ooi_name = ooi  # organism name resolved below via esummary
    else:
        ooi, all_entrez = parse_result_csv(args.result)
        background = dedupe_keep_order(all_entrez)
        input_genes = dedupe_keep_order(all_entrez[:args.top_n])

    if not background:
        log("No Entrez GeneIDs found in %s - nothing to enrich" % args.result)
        return 0

    # --- resolve organism/taxon -------------------------------------------
    try:
        taxid, ooi_name = resolve_taxid(ooi)
    except Exception as exc:
        log("Could not resolve taxid for %s (%s) - enrichment skipped"
            % (ooi, exc))
        if args.aux:
            if args.out:
                with open(args.out, "w", newline="") as _fh:
                    write_aux_table(_fh, [])
            else:
                write_aux_table(sys.stdout, [])
        return 0

    log("Enrichment: organism of interest %s (taxid %s)" % (ooi_name, taxid))
    log("background: %d genes, input: %d genes" % (len(background),
                                                   len(input_genes)))

    # --- GO branch (independent, non-fatal) --------------------------------
    go_rows, _go_names = [], {}
    if not args.no_go:
        try:
            go_rows, _go_names, _N, _K = run_go(
                background, input_genes, taxid, args.cache_dir,
                args.min_genes, args.max_q)
        except Exception as exc:
            log("GO enrichment failed (non-fatal): %s" % exc)

    # --- KEGG branch (independent, non-fatal) -----------------------------
    kegg_rows = []
    if not args.no_kegg:
        try:
            kegg_rows, _kegg_names, _N, _K = run_kegg(
                background, input_genes, taxid, ooi_name,
                args.min_genes, args.max_q)
        except Exception as exc:
            log("KEGG enrichment failed (non-fatal): %s" % exc)

    # --- aux table output ---------------------------------------------------
    if args.aux:
        gene_terms = {}
        for source, rows in (("GO", go_rows), ("KEGG", kegg_rows)):
            for r in rows:
                for g in r["genes"]:
                    gene_terms.setdefault(g, []).append(
                        "%s:%s" % (source, r.get("name", r["term_id"])))
        seen = set()
        out_rows = []
        for fields, gid in table_rows:
            if not gid or gid in seen or gid not in gene_terms:
                continue
            seen.add(gid)
            out_rows.append((fields, gid, gene_terms[gid]))
        if args.out:
            with open(args.out, "w", newline="") as _fh:
                write_aux_table(_fh, out_rows)
            log("aux: wrote %d enriched target rows to %s"
                % (len(out_rows), args.out))
        else:
            write_aux_table(sys.stdout, out_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())