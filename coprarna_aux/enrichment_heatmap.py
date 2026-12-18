#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
enrichment_heatmap.py -- heatmap of the local GO/KEGG enrichment produced by
enrich_local.py. Replaces the old R + phantomjs rasterization chain
(extract_functional_enriched.R / make_heatmap_json.pl / rasterize.js).

Reads enrichment_GO.tsv, enrichment_KEGG.tsv and enrichment_DAVID.tsv (the
last one only present when DAVID enrichment was selected; written by
make_david_enrichment_tsv.pl) from the current directory, plots the most
significant terms (rows) against the predicted target genes that fall into
at least one of them (columns) and writes enriched_heatmap_big.png and
enriched_heatmap_big.pdf.

Usage:
    enrichment_heatmap.py [CopraRNA_result_all.csv] [--max-terms 30]
"""

import argparse
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

GENEID_RE = re.compile(r"GeneID:(\d+)")


def read_tsv(path):
    if not os.path.isfile(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gene_labels(result_csv, wanted):
    """locus_tag per Entrez GeneID from the OOI column of the result CSV."""
    labels = {}
    if not result_csv or not os.path.isfile(result_csv):
        return labels
    with open(result_csv) as fh:
        fh.readline()  # header
        for line in fh:
            fields = line.rstrip("\n").split(",")
            if len(fields) < 3:
                continue
            m = GENEID_RE.search(fields[2])
            if not m or m.group(1) not in wanted or m.group(1) in labels:
                continue
            labels[m.group(1)] = fields[2].split("(")[0]
    return labels


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Heatmap of CopraRNA GO/KEGG enrichment terms "
                    "(written by enrich_local.py).")
    ap.add_argument("result", nargs="?", default=None,
                    help="CopraRNA_result_all.csv (optional, used to label "
                         "columns with locus tags)")
    ap.add_argument("--go", default="enrichment_GO.tsv")
    ap.add_argument("--kegg", default="enrichment_KEGG.tsv")
    ap.add_argument("--david", default="enrichment_DAVID.tsv",
                    help="DAVID term table (make_david_enrichment_tsv.pl; "
                         "only present when DAVID enrichment was selected)")
    ap.add_argument("--out", default="enriched_heatmap_big",
                    help="output file prefix (default: enriched_heatmap_big)")
    ap.add_argument("--max-terms", type=int, default=30,
                    help="maximum number of terms to plot (default: 30)")
    args = ap.parse_args(argv)

    terms = []
    for path, source in ((args.go, "GO"), (args.kegg, "KEGG"),
                         (args.david, "DAVID")):
        for row in read_tsv(path):
            row["_source"] = source
            terms.append(row)
    if not terms:
        print("heatmap: no enrichment terms found; nothing to plot")
        return 0

    terms.sort(key=lambda r: (float(r["q_value"]), float(r["p_value"])))
    terms = terms[:args.max_terms]

    # columns: input genes appearing in at least one plotted term
    genes = []
    seen = set()
    for r in terms:
        for g in r["entrez_gene_ids"].split(","):
            g = g.strip()
            if g and g not in seen:
                seen.add(g)
                genes.append(g)
    if not genes:
        print("heatmap: no genes in the enrichment terms; nothing to plot")
        return 0

    labels = gene_labels(args.result, seen)

    matrix = np.zeros((len(terms), len(genes)))
    for i, r in enumerate(terms):
        in_term = {g.strip() for g in r["entrez_gene_ids"].split(",")}
        for j, g in enumerate(genes):
            matrix[i, j] = 1.0 if g in in_term else 0.0

    fig_w = max(8.0, min(24.0, 1.5 + 0.3 * len(genes)))
    fig_h = max(4.0, 1.2 + 0.4 * len(terms))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    cmap = matplotlib.colors.ListedColormap(["#f2f2f2", "#2166ac"])
    ax.imshow(matrix, cmap=cmap, aspect="auto", vmin=0.0, vmax=1.0)

    row_labels = []
    for r in terms:
        name = r["term_name"]
        if len(name) > 60:
            name = name[:57] + "..."
        row_labels.append("[%s] %s  (k=%s, q=%.1e)"
                          % (r["_source"], name, r["input_genes_in_term"],
                             float(r["q_value"])))
    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels(row_labels, fontsize=7)

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([labels.get(g, g) for g in genes],
                       rotation=90, fontsize=6)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(terms), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.6)
    ax.tick_params(which="minor", length=0)

    source_counts = {}
    for r in terms:
        source_counts[r["_source"]] = source_counts.get(r["_source"], 0) + 1
    title_parts = ", ".join("%d %s" % (source_counts[s], s)
                            for s in ("GO", "KEGG", "DAVID")
                            if source_counts.get(s))
    ax.set_title("CopraRNA functional enrichment (%s terms, top %d terms shown)"
                 % (title_parts, len(terms)), fontsize=10)
    fig.tight_layout()
    fig.savefig(args.out + ".png", dpi=200)
    fig.savefig(args.out + ".pdf")
    plt.close(fig)
    print("heatmap: wrote %s.png and %s.pdf (%d terms x %d genes)"
          % (args.out, args.out, len(terms), len(genes)))
    return 0


if __name__ == "__main__":
    sys.exit(main())