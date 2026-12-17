# CopraRNA [![GitHub](https://img.shields.io/github/tag/PatrickRWright/CopraRNA.svg)](https://github.com/PatrickRWright/CopraRNA/releases)  [![Bioconda](https://anaconda.org/bioconda/coprarna/badges/version.svg)](https://anaconda.org/bioconda/coprarna) [![Docker Repository on Quay](https://quay.io/repository/biocontainers/coprarna/status "Docker Repository on Quay")](https://quay.io/repository/biocontainers/coprarna)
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
> - **Hardened functional enrichment**: the DAVID webservice (`david-d.ncifcrf.gov`) is permanently
>   offline. The `--enrich` option now fails fast and cleanly (60 s timeout, non-fatal fallback
>   message in `Enrichment/termClusterReport.txt`) instead of hanging or crashing the run.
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

For testing or ad hoc use of CopraRNA, you can use the upstream webinterface at the

**==> [Freiburg RNA tools CopraRNA webserver](http://rna.informatik.uni-freiburg.de/CopraRNA/) <==**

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
  - [Legacy installation via conda / docker](#instconda)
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
the required perl modules, the R packages, and the python SOAP client. All lines should read `OK`.

## <a name="deps" /> Dependency notes

Most dependencies are installed at their latest compatible version. A few are pinned, because
newer (or different) versions break the pipeline:

| Package | Pin | Reason |
|---|---|---|
| `intarna` | `=2.4.1`, build `pl5321h7ff8a90_2` | IntaRNA 3.x removed the `--outCsvCols`/`E_norm`/seed CSV columns that CopraRNA parses. The pinned build additionally keeps boost-cpp 1.74 (icu-68), which phantomjs 2.1.1 requires; newer builds either declare an unversioned boost-cpp dependency or need icu ≥ 70. |
| `emboss` | `=6.6.0` | Last EMBOSS release shipping `distmat` (16S distance matrix; removed in EMBOSS 7.x). |
| `domclust` | `=1.2.8a` | No newer release exists. |
| `phantomjs` | `=2.1.1` | Only used to rasterize the optional `--enrich` heatmap; needs the boost/icu combination above. |

Everything else — `blast` (blast+), `mafft`, `clustalo`, `embassy-phylip` (`fneighbor`), perl +
BioPerl/Bio-EUtilities, R + `seqinr`/`robustrankaggreg`/`pheatmap`, python + `suds`,
ImageMagick, and the GNU coreutils — is at the latest available version. The complete, exact
dependency set is recorded in [`pixi.lock`](pixi.lock).

## <a name="instconda" /> Legacy installation via conda / docker

The original bioconda package and docker container still exist and install the **upstream**
pipeline (legacy `blastall`, unhardened DAVID enrichment). The blast+ migration and DAVID
fail-fast changes of this fork are **not** part of those packages — use the pixi installation
above to get them.

```bash
conda create -n coprarnaenv -c bioconda -c conda-forge coprarna
source activate coprarnaenv
```

or via [docker](https://docs.docker.com/engine/installation/):

```bash
docker run -i -t quay.io/biocontainers/coprarna:2.1.0--0 /bin/bash
```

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
- `--enrich` expects the DAVID webservice, which is currently offline. The run still completes;
  `Enrichment/termClusterReport.txt` will contain a fallback message instead of an enrichment.

The following options are available:

- `--help` : help
- `--srnaseq` : FASTA file with small RNA sequences (def:input_sRNA.fa)
- `--region` : region to scan in whole genome target prediction (def:5utr)
    - '5utr' for start codon
    - '3utr' for stop codon
    - 'cds' for entire transcript
- `--ntup` : amount of nucleotides upstream of '--region' to parse for targeting (def:200)
- `--ntdown` : amount of nucleotides downstream of '--region' to parse for targeting (def:100)
- `--cores` : amount of cores to use for parallel computation (def:1)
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
- `--websrv` : switch to provide webserver output files (def:off)
- `--noclean` : switch to prevent removal of temporary files (def:off)
- `--enrich` : if entered then DAVID-WS functional enrichment is calculated with given amount of top predictions (def:off; webservice currently offline — see notes above)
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