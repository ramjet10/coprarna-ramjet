# CopraRNA [![GitHub](https://img.shields.io/github/tag/PatrickRWright/CopraRNA.svg)](https://github.com/PatrickRWright/CopraRNA/releases)
![CopraRNA](https://raw.githubusercontent.com/PatrickRWright/CopraRNA/master/copra_sRNA.jpg "CopraRNA")

**Phylogenetic target prediction for prokaryotic *trans*-acting small RNAs**

> **This repository is a fork/recreation of [CopraRNA](https://github.com/PatrickRWright/CopraRNA) v2.1.3**
> by Patrick R. Wright et al. (Freiburg RNA tools, University of Freiburg). The algorithm and the
> original implementation are due to the original authors, who are **not involved** in the
> development or maintenance of this fork. If you use CopraRNA in your research, please cite their
> publications (see [Citation](#citation) below).
>
> This fork keeps CopraRNA runnable and maintainable on current systems. What changed:
>
> - **Reproducible [pixi](https://pixi.sh) environment** (`pixi.toml` / `pixi.lock`) replaces the
>   legacy conda/bioconda installation; everything runs through `pixi run` with no manual activation.
> - **Migrated from legacy BLAST to blast+**: `formatdb`/`blastall` replaced by
>   `makeblastdb`/`blastp` (the legacy binaries are no longer installable on modern systems).
> - **Functional enrichment: local GO + KEGG engine, plus the original DAVID web service**: the
>   fork's `--enrich` runs a fully local enrichment engine (`coprarna_aux/enrich_local.py`):
>   hypergeometric test with Benjamini-Hochberg FDR correction against NCBI gene2go GO
>   annotations and KEGG organism-specific pathways — reproducible, offline, no session or
>   login. The original **DAVID** enrichment is restored as a third, selectable source: the
>   endpoint CopraRNA used (`david-d.ncifcrf.gov`) is dead, but DAVID itself moved to
>   <https://davidbioinformatics.nih.gov> in March 2024 and is actively maintained (2025
>   update: [NAR 54(W1):W367–W373](https://doi.org/10.1093/nar/gkag470)); its SOAP web service
>   now requires a registered email (`--david-email`). Sources combine arbitrarily via
>   `--enrich-go` / `--enrich-kegg` / `--enrich-david` (def: `go,kegg`, or `david` — the
>   original pipeline behavior — if `--david-email` is set). DAVID results keep the original
>   `termClusterReport.txt` format (plus a heatmap-compatible TSV); every selected source feeds
>   one matplotlib heatmap. Each source is independent and non-fatal; results go to
>   `Enrichment/enrichment_GO.tsv`, `Enrichment/enrichment_KEGG.tsv`,
>   `Enrichment/enrichment_DAVID.tsv`, `Enrichment/aux_table.csv` and the heatmap.
> - **Faster whole-genome prediction**: the dominant IntaRNA phase no longer leaves most cores
>   idle. Each per-organism IntaRNA job now receives `floor(cores / organisms)` internal threads
>   (max 32), and NCBI genome downloads and region parsing are parallelized. Threading is
>   result-neutral (verified byte-identical outputs after the energy sort; threads-1 output even
>   matches the single-threaded run byte-for-byte), so results are unchanged — only faster.
>   Measured: 7.4× speedup of the IntaRNA phase (2371 s → 321 s on one organism); a full
>   4-organism run with `--cores 30` completed in 22 m 47 s with byte-identical intermediates.
> - **Environment smoke test**: `pixi run check-env` validates every dependency before you run.
> - **Verified end-to-end** with a real prediction (RyhB family: *E. coli* K-12, *Shigella flexneri*,
>   *Salmonella* Typhimurium); helper script `build_ryhb_input.pl` shows how to build such inputs.

CopraRNA is a tool for sRNA target prediction. It computes whole genome target predictions
by combination of distinct whole genome IntaRNA predictions. As input CopraRNA requires
at least 3 homologous sRNA sequences from 3 distinct organisms in FASTA format.
Furthermore, each organisms' genome has to be part of the NCBI Reference Sequence (RefSeq)
database (i.e. it should have exactly this NZ_* or this NC_XXXXXX format where * stands
for any character and X stands for a digit between 0 and 9). Depending on sequence length
(target and sRNA), amount of input organisms and genome sizes, CopraRNA can take up to 24h
or longer to compute. In most cases it is significantly faster. It is suggested to run CopraRNA
on a machine with at least 8 GB of memory.

CopraRNA produces a lot of file I/O. It is suggested to run CopraRNA in a dedicated
empty directory to avoid unexpected behavior.

## Citation
If you use CopraRNA, please cite the original publications:
- [Comparative genomics boosts target prediction for bacterial small RNAs](http://dx.doi.org/10.1073/pnas.1303248110)
  Patrick R. Wright, Andreas S. Richter, Kai Papenfort, Martin Mann, Jörg Vogel, Wolfgang R. Hess, Rolf Backofenb, and Jens Georg
  Proceedings of the National Academy of Sciences of the USA, 110, E3487-E3496, 2013, DOI(10.1073/pnas.1303248110).
- [CopraRNA and IntaRNA: predicting small RNA targets, networks and interaction domains](http://dx.doi.org/10.1093/nar/gku359)
  Patrick R. Wright, Jens Georg, Martin Mann, Dragos A. Sorescu, Andreas S. Richter, Steffen Lott, Robert Kleinkauf, Wolfgang R. Hess, and Rolf Backofen
  Nucleic Acids Research, 42, W119-W123, 2014, DOI(10.1093/nar/gku359).

<br /><br />
<a name="doc" />
# Documentation

## Overview

The following topics are covered by this documentation:

- [Installation](#install)
  - [Requirements](#reqs)
  - [Installation via pixi](#instpixi)
  - [Verifying the installation](#instverify)
  - [Dependency notes](#deps)
- [Usage and Parameters](#usage)
- [Update CopraRNA available organisms](#updateava)

<br /><br />
<a name="install" />
# Installation

## <a name="reqs" /> Requirements

- Linux x86_64 (the locked environment targets `linux-64`)
- [pixi](https://pixi.sh) (≥ 0.70):

  ```bash
  curl -fsSL https://pixi.sh/install.sh | bash
  ```

## <a name="instpixi" /> Installation via pixi (recommended)

Clone this repository and let pixi create the fully pinned environment:

```bash
git clone https://github.com/ramjet10/coprarna-ramjet.git
cd coprarna-ramjet
pixi install
```

`pixi install` resolves `pixi.lock` and creates the environment under `.pixi/` (gitignored).
There is **no activation step** — every command is executed via `pixi run`, which activates the
environment automatically and runs the command in your current working directory.

## <a name="instverify" /> Verifying the installation

```bash
pixi run check-env
```

This smoke-tests every dependency: all required binaries (IntaRNA, mafft, clustalo, `distmat`,
`fneighbor`, domclust, `makeblastdb`/`blastp`, R, perl, python, ImageMagick `convert`, zip),
the required perl modules, the R packages, and the python packages (`numpy`, `matplotlib`,
`suds`). All lines should read `OK`.

## <a name="deps" /> Dependency notes

Most dependencies are installed at their latest compatible version. A few are pinned, because
newer (or different) versions break the pipeline:

| Package | Pin | Reason |
|---|---|---|
| `intarna` | `=2.4.1` | IntaRNA 3.x removed the `--outCsvCols`/`E_norm`/seed CSV columns that CopraRNA parses. |
| `emboss` | `=6.6.0` | Last EMBOSS release shipping `distmat` (16S distance matrix; removed in EMBOSS 7.x). |
| `domclust` | `=1.2.8a` | No newer release exists. |

Everything else — `blast` (blast+), `mafft`, `clustalo`, `embassy-phylip` (`fneighbor`), perl +
BioPerl/Bio-EUtilities, R + `seqinr`/`robustrankaggreg`/`pheatmap`, python +
`numpy`/`matplotlib`/`suds` (SOAP client for the DAVID web service),
ImageMagick, and the GNU coreutils — is at the latest available version. The complete, exact
dependency set is recorded in [`pixi.lock`](pixi.lock).

<br /><br />
<a name="usage" />
# Usage and parameters

CopraRNA writes many files into the current working directory, so run it from a **dedicated,
empty directory** (anywhere inside the repository tree works):

```bash
mkdir my_run && cd my_run
pixi run coprarna -- --srnaseq input_sRNA.fa --cores 8
```

Notes:

- Arguments after `--` are forwarded verbatim to `CopraRNA2.pl` (the `coprarna` pixi task invokes
  `$PIXI_PROJECT_ROOT/CopraRNA2.pl`, so it works from any directory inside the workspace).
- If your run directory is **outside** the repository, pass the manifest explicitly:
  `pixi run --manifest-path /path/to/coprarna-ramjet/pixi.toml coprarna -- --srnaseq ... `
- **Input requirements**: ≥ 3 homologous sRNA sequences; FASTA headers must be bare RefSeq
  accessions (`NC_XXXXXX` / `NZ_*`) listed in `coprarna_aux/kegg2refseqnew.csv`; no gap characters;
  the first sequence is the organism of interest. Genomes for all organisms are downloaded
  automatically (or can be pre-placed as `.gb` files in the run directory to skip the download).
- `--enrich`: computes functional enrichment for the given amount of top predictions. Sources
  are selectable in any combination: `--enrich-go` (local, NCBI gene2go), `--enrich-kegg`
  (local, KEGG pathways) and `--enrich-david` (DAVID web service). With no source flags the
  default is `go,kegg` — or `david` (the original CopraRNA behavior) if `--david-email` is set.
  - The local sources download gene2go.gz (~1.4 GB) once into the repository's `data_cache/`
    directory on the first run and reuse it afterwards. Both are optional and non-fatal:
    organisms without GO/KEGG annotations simply produce no enrichment.
  - DAVID: the web service moved to <https://davidbioinformatics.nih.gov> and now requires a
    registered email — pass it with `--david-email` (it is only used to authenticate against
    DAVID at runtime). Register at
    <https://davidbioinformatics.nih.gov/webservice/register.htm> (organization email).
    `--enrich-david` without a (registered) email prints a warning and skips DAVID while the
    other sources continue. If no source
    returns enrichment, a notice is written to `Enrichment/enrichment_unavailable.txt`.

The following options are available:

- `--help` : help
- `--srnaseq` : FASTA file with small RNA sequences (def:input_sRNA.fa)
- `--region` : region to scan in whole genome target prediction (def:5utr)
    - '5utr' for start codon
    - '3utr' for stop codon
    - 'cds' for entire transcript
- `--ntup` : amount of nucleotides upstream of '--region' to parse for targeting (def:200)
- `--ntdown` : amount of nucleotides downstream of '--region' to parse for targeting (def:100)
- `--cores` : amount of cores to use for parallel computation (def:1). Use your **physical core**
  count (hyperthreads add little for this DP workload). The dominant whole-genome IntaRNA phase
  splits these cores automatically: each of the per-organism parallel IntaRNA jobs receives
  `floor(cores / organisms)` internal IntaRNA threads (max 32), so even a small number of organisms
  can keep all cores busy. Note that IntaRNA threads multiply its memory use — fine for bacterial
  genomes at this scale.
- `--rcsize` : minimum amount (%) of putative target homologs that need to be available for a target cluster 
               to be considered in the CopraRNA1 part (see --cop1) of the prediction (def:0.5)
- `--winsize`                 IntaRNA target (--tAccW) window size parameter (def:150)
- `--maxbpdist`               IntaRNA target (--tAccL) maximum base pair distance parameter (def:100)
- `--cop1`                    switch for CopraRNA1 prediction (def:off)
- `--cons`                    controls consensus prediction (def:0)
    - '0' for off
    - '1' for organism of interest based consensus
    - '2' for overall consensus based prediction
- `--verbose` : switch to print verbose output to terminal during computation (def:off)
- `--noclean` : switch to prevent removal of temporary files (def:off)
- `--enrich` : if entered then functional enrichment is calculated for the given amount of top predictions (def:off; see notes above)
- `--enrich-go` / `--enrich-kegg` / `--enrich-david` : select the enrichment source(s), any combination (def: none of these set -> `go,kegg`, or `david` if `--david-email` is set)
- `--david-email` : email registered with the DAVID web service; required for `--enrich-david` (def: none)
- `--nooi` : if set then the CopraRNA2 prediction mode is set not to focus on the organism of interest (def:off)
- `--ooifilt` : post processing filter for organism of interest p-value 0=off (def:0)
- `--root` : specifies root function to apply to the weights (def:1)
- `--topcount` : specifies the amount of top predictions to return and use for the extended regions plots (def:200)

<br /><br />
<a name="updateava" />
# Update CopraRNA available organisms

In the update_kegg2refseq directory you create a new run directory
```bash
mkdir run
```
and change into this directory
```bash
cd run 
```
Here you can execute build_kegg2refseq.pl through pixi (so that the environment is active)
```bash
pixi run perl ../build_kegg2refseq.pl 
```
which will download prokaryotes.txt from the
NCBI and process it into the files CopraRNA_available_organisms.txt and kegg2refseqnew.csv.
These two files must then be copied into coprarna_aux where they override their older versions.