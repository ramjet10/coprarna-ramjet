#!/usr/bin/env perl
# fork: converts the DAVID term cluster report (termClusterReport.txt, written
# by make_enrichment_table_from_py_output.pl from the DAVID-WS output) into
# enrichment_DAVID.tsv -- the heatmap-compatible table with the same schema
# enrich_local.py writes for GO/KEGG. This lets enrichment_heatmap.py render
# DAVID enrichment alongside the local sources (the original R + phantomjs
# heatmap chain is gone; phantomjs is unmaintained and no longer packaged).

use strict;
use warnings;

my $report = $ARGV[0] || "termClusterReport.txt";
my $out    = $ARGV[1] || "-";    # "-" = stdout

open(MYDATA, $report) or die("\nError: cannot open file $report at make_david_enrichment_tsv.pl\n\n");
open(OUT, ">", $out) or die("\nError: cannot open output file $out at make_david_enrichment_tsv.pl\n\n") if ($out ne "-");
if ($out eq "-") { *OUT = *STDOUT; }

# same header as enrich_local.py's enrichment_GO/KEGG.tsv
print OUT join("\t", qw(source term_id term_name input_genes_in_term
                        term_background_genes background_total input_total
                        p_value q_value fold_enrichment entrez_gene_ids)), "\n";

my $nTerms = 0;
while (my $line = <MYDATA>) {
    chomp $line;
    my @fields = split(/\t/, $line);
    # data rows only: Category Term Count % Pvalue Genes List Total Pop Hits
    #                  Pop Total Fold Enrichment Bonferroni Benjamini FDR
    # ("Annotation Cluster" lines and blank lines have fewer fields)
    next unless (scalar(@fields) >= 13);
    next if ($fields[0] eq "Category"); # skip the column header row

    my ($category, $term, $count, $percent, $pvalue, $genes, $listTotal,
        $popHits, $popTotal, $fold, $bonferroni, $benjamini, $fdr) = @fields;

    print OUT join("\t",
        "DAVID",          # source
        $term,            # term_id (DAVID reports no separate term id)
        "$category: $term",
        $count,           # input_genes_in_term
        $popHits,         # term_background_genes
        $popTotal,        # background_total
        $listTotal,       # input_total
        $pvalue,          # p_value (DAVID ease/Pvalue)
        $benjamini,       # q_value (Benjamini-Hochberg adjusted)
        $fold,            # fold_enrichment
        $genes            # entrez_gene_ids (comma separated)
    ) . "\n";
    $nTerms++;
}

close MYDATA;
close OUT if ($out ne "-");
print STDERR "make_david_enrichment_tsv: wrote $nTerms DAVID terms\n";