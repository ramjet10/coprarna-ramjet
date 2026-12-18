#!/usr/bin/env perl

use strict;
use warnings;

print "
CopraRNA - archive README

License: MIT

When using CopraRNA please cite:
Patrick R. Wright, et al. 
Comparative genomics boosts target prediction for bacterial small RNAs
Proc Natl Acad Sci USA, 2013, 110 (37), E3487–E3496

and/or

Patrick R. Wright, et al.
CopraRNA and IntaRNA: predicting small RNA targets, networks and interaction domains
Nucleic Acids Research, 2014, 42 (W1), W119-W123

If you run into problems or have any questions, please do not hesitate to
contact us at:
rna\@informatik.uni-freiburg.de


-- Archive file explanations

CopraRNA_result.csv:
This is the final result table of your CopraRNA run.
It contains the the amount of predictions specified by the
topcount parameter (def: 200). If less than this amount
of predictions is returned then the the file contains
all possible predictions.

CopraRNA_result_all.csv:
This is the non truncated version of the CopraRNA result.
It contains all possible CopraRNA predictions.

CopraRNA_option_file.txt:
This file contains the set of input options.

16s_sequences.fa/.aln (in Phylogeny):
This is the FASTA file containing the (aligned) 16s sequences that
the phylogeny is calculated on.

compatible.treefile/.fneighbor (in Phylogeny):
These files stores the 16s phylogeny.

compatible.distmat (in Phylogeny):
This file contains the distance matrix for the 16s phylogeny.

zscore.weight/weights.warning:
The unrooted weights for the individual organisms are stored in this file.
If an organism has a weight greater than 0.5 then this is reported in
weights.warning.

cluster.tab:
This tab delimited file contains the clusters of homologous 
protein coding genes throughout the organisms participating 
in the prediction. The clusters are computed with DomClust.

*regions *pdf *ps *png (in Regions_plots):
These image files contain the regions plots of your run.

*.fa.intarna.csv (in IntaRNA):
These files contain the results of the single IntaRNA whole
genome predictions for each organism participating in the analysis.
One of these files is created per organism.

ncrna.fa (in FASTA):
This FASTA contains the sequences you submitted.

*_upfromstartpos_*_down_*.fa (in FASTA):
These FASTA files contain the putative target sequences of the
respective organisms in the prediction.

*tags.clustered*:
These files contain the IntaRNA predictions for for the clusters
of homologous putative targets. _rcsize is the truncated input
for the CopraRNA 1 thread (only if -cop1 was set).

target_sequences_orgofint.fa: (only if -websrv was set // in FASTA)
This FASTA contains the putative target sequences extracted from the
organism of interest's genome. It is a copy of one of the
*_upfromstartpos_*_down_*.fa files. 

coprarna_websrv_table.csv: (only if -websrv was set)
This csv table contains the data for the Freiburg RNA tools webserver frontend.

CopraRNA_result.map_evo_align: (only if -websrv was set)
The file is used to post process the predictions for the webserver frontend.

enrichment_GO.tsv/enrichment_KEGG.tsv/enrichment_DAVID.tsv: (only for the enrichment sources selected with -enrich-go/-enrich-kegg/-enrich-david that returned terms // in Enrichment)
These files contain the functional enrichment (GO from NCBI gene2go, KEGG
pathways, and/or the DAVID web service) for the amount of candidates
specified in the -enrich parameter. Each file is a tab-separated table
with one row per significantly enriched term (hypergeometric test with
Benjamini-Hochberg FDR correction; DAVID provides its own adjusted
p-values). The DAVID table is converted from termClusterReport.txt.

termClusterReport.txt: (only if -enrich-david was set and DAVID returned terms // in Enrichment)
The DAVID term cluster report in the original CopraRNA format: clusters of
enriched terms with enrichment scores and the contributing gene lists.

enrichment_unavailable.txt: (only if -enrich was specified but no selected source returned enrichment // in Enrichment)
Fallback message: none of the selected enrichment sources returned
significantly enriched terms for the organism of interest.

aux_table.csv: (only if a local GO/KEGG source was selected // in Enrichment)
This is the auxilliary enrichment file for the organism of interest: one row
per single-organism IntaRNA target that falls into an enriched GO/KEGG term,
with the term names in the functional_terms column.

aux_table_david.csv: (only if -enrich-david was set and DAVID returned terms // in Enrichment)
The DAVID variant of the auxilliary enrichment file (original CopraRNA
format): one row per single-organism IntaRNA target that falls into a
DAVID-enriched term, with the term names in the functional_terms column.

org_of_interest_aux_enrichment.txt: (only if -enrich-david was set // in Enrichment)
Raw DAVID aux enrichment output: per enriched DAVID term, the single
organism targets not covered by the consensus enrichment, annotated as
EntrezGeneID(locus_tag|gene_name|target_start|target_end).

enriched_heatmap_big.*: (in Enrichment)
pdf and png files for the functional enrichment heatmap (most significant
terms vs. the enriched predicted targets).

sRNA_conservation_heatmap.pdf:
This file shows the interaction conservation of the top 25 predictions.

evo_alignments.zip:
This archive contains the alignments of the clusters of putative target
sequences with an annotation to visualize the interaction sites and consensus
interaction regions in Jalview.

all_predictions (not made if -cop1):
This directory contains the results for all modes available in CopraRNA 2. 

Rdata:
Precomputed R data environments. 

README.txt:
This file.

";
