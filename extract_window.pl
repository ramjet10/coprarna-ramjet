#!/usr/bin/env perl
# Extract a window around a Salmonella blastn hit (minus strand) for inspection.
use strict;
use warnings;

my ($acc, $from, $to, $out) = @ARGV;
die "usage: extract_window.pl ACC from to outfile\n" unless defined $out;

open(my $fh, "<", "test_run_ryhb/$acc.gb") or die "$acc.gb: $!";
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

my $win = substr($seq, $from - 1, $to - $from + 1);
$win = reverse $win;
$win =~ tr/ACGTacgt/TGCAtgca/;   # minus strand -> gene orientation

open(my $of, ">", $out) or die $!;
print $of ">${acc}_win_${from}_${to}_minus\n$win\n";
close $of;
print "wrote $out (", length($win), " nt)\n";