#!/usr/bin/env perl
# Build a RyhB-family sRNA input FASTA for the CopraRNA end-to-end smoke test.
# - E. coli K-12 (NC_000913): ryhB taken from its annotated ncRNA feature.
# - Salmonella Typhimurium LT2 (NC_003197) and Shigella flexneri 301 (NC_004337):
#   ryhB is not annotated, so the homologous region is located by blastn against
#   the GenBank genome file and extracted (reverse-complemented when the hit is
#   on the minus strand, so all three sRNAs share E. coli RyhB's 5'->3' gene
#   orientation).
# Genome sequences are read straight from the GenBank ORIGIN block (no BioPerl
# for the whole genomes) and converted to plain FASTA before blastn.
use strict;
use warnings;
use Bio::SeqIO;

my $dir   = "test_run_ryhb";
my $prep  = ".ryhb_prep";
mkdir $prep unless -d $prep;

sub revcomp { my $s = shift; $s = reverse $s; $s =~ tr/ACGTacgt/TGCAtgca/; return $s; }

# Extract the full sequence from a GenBank ORIGIN block.
sub gb_sequence {
    my $file = shift;
    open(my $fh, "<", $file) or die "$file: $!";
    my ($in_origin, $seq) = (0, "");
    while (my $line = <$fh>) {
        if ($line =~ /^ORIGIN/) { $in_origin = 1; next; }
        last if $line =~ m{^//};
        next unless $in_origin;
        $line =~ s/\d//g;
        $line =~ s/\s+//g;
        $seq .= $line;
    }
    close $fh;
    die "no ORIGIN sequence in $file\n" unless length $seq;
    return uc($seq);
}

# --- Step 1: extract E. coli K-12 RyhB (annotated ncRNA, gene=ryhB) ---
my %orgs;
my $in = Bio::SeqIO->new(-file => "$dir/NC_000913.gb", -format => "genbank");
while (my $seq = $in->next_seq()) {
    foreach my $f ($seq->get_SeqFeatures()) {
        next unless $f->primary_tag eq "ncRNA";
        next unless $f->has_tag("gene");
        my @g = $f->get_tag_values("gene");
        next unless $g[0] eq "ryhB";
        $orgs{"NC_000913"} = $f->seq->seq;   # 5'->3' w.r.t. the feature
        print "E. coli RyhB (NC_000913): ", length($f->seq->seq), " nt\n";
    }
}
die "no ryhB ncRNA found in NC_000913\n" unless exists $orgs{"NC_000913"};

# --- Step 2: query FASTA ---
open(my $qf, ">", "$prep/ecoli_ryhb.fa") or die $!;
print $qf ">ecoli_ryhB\n$orgs{NC_000913}\n";
close $qf;

# --- Step 3: write plain-FASTA genome files (blastn -subject does NOT read
# GenBank; it would misparse the feature table as sequence) ---
my %genomes;
foreach my $acc ("NC_003197", "NC_004337") {
    my $seq = gb_sequence("$dir/$acc.gb");
    $genomes{$acc} = $seq;
    open(my $gf, ">", "$prep/$acc.fa") or die $!;
    print $gf ">$acc\n$seq\n";
    close $gf;
    print "$acc genome: ", length($seq), " nt\n";
}

# --- Step 4: blastn query vs each genome FASTA ---
foreach my $acc ("NC_003197", "NC_004337") {
    system("blastn -query $prep/ecoli_ryhb.fa -subject $prep/$acc.fa "
         . "-outfmt 6 -evalue 1e-3 -max_target_seqs 5 > $prep/$acc.blastn.tsv") == 0
        or die "blastn failed for $acc\n";
}

# --- Step 5: parse best hit per genome, extract homologous region ---
foreach my $acc ("NC_003197", "NC_004337") {
    open(my $bf, "<", "$prep/$acc.blastn.tsv") or die $!;
    my @lines = <$bf>;
    close $bf;
    chomp @lines;
    @lines = grep { length } @lines;
    die "no blastn hits for $acc\n" unless @lines;
    print "--- $acc top hits ---\n$_\n" for @lines[0 .. ($#lines < 2 ? $#lines : 2)];

    my @c = split(/\t/, $lines[0]);          # best hit = first line
    my ($sstart, $send) = @c[8, 9];
    my ($lo, $hi) = ($sstart < $send ? ($sstart, $send) : ($send, $sstart));
    my $minus = ($sstart > $send);

    my $subj = $genomes{$acc};
    die "$acc: hit end $hi beyond genome length " . length($subj) . "\n"
        if $hi > length($subj);
    my $region = substr($subj, $lo - 1, $hi - $lo + 1);
    $region = revcomp($region) if $minus;
    $orgs{$acc} = $region;
    printf "%s homolog: %d nt (pident=%s, span=%d, strand=%s, qlen=%d)\n",
        $acc, length($region), $c[2], $hi - $lo + 1, ($minus ? "-" : "+"),
        length($orgs{"NC_000913"});
}

# --- Step 5: write final input FASTA (E. coli first = organism of interest) ---
open(my $out, ">", "$dir/ryhB_family.fa") or die $!;
foreach my $acc ("NC_000913", "NC_004337", "NC_003197") {
    print $out ">$acc\n$orgs{$acc}\n";
}
close $out;
print "wrote $dir/ryhB_family.fa\n";