#!/usr/bin/env perl
# Reduce a Google Books 1-gram file (read on stdin, already decompressed) to
# per-year count histograms, for two filter variants at once:
#
#   report   - the word consists only of Unicode letters and combining marks
#              (\p{L}\p{M}); a (word, year) row is kept when match_count >= 50.
#   code2015 - the 2015 awk filter: drop words matching /[0-9!_.]/; keep a row
#              when volume_count > 50; the match_count is what gets counted.
#
# Accepts both line formats:
#   2012: ngram TAB year TAB match_count TAB volume_count
#   2020: ngram TAB year,match_count,volume_count TAB year,match,volumes ...
#
# Output (stdout), tab-separated, sorted, no header:
#   variant  year  count  n_words
# where n_words is the number of words whose count in that year equals count.
#
# Usage: ngram_histogram.pl [min_year] < file
use strict;
use warnings;

my $min_year = shift // 1800;
my $min_match_report = 50;   # report: match_count >= 50
my $min_volume_code = 50;    # code2015: volume_count > 50

my %hist;
my ($last_word, $ok_report, $ok_code) = ("\0", 0, 0);

sub report_ok {
  my ($w) = @_;
  return 1 if $w =~ /\A[A-Za-z]+\z/;
  # Any ASCII byte that is not a letter (digits, punctuation, _, space...)
  return 0 if $w =~ /[\x00-\x40\x5b-\x60\x7b-\x7f]/;
  my $d = $w;
  return 0 unless utf8::decode($d);
  return $d =~ /\A[\p{L}\p{M}]+\z/ ? 1 : 0;
}

sub code2015_ok {
  my ($w) = @_;
  return $w =~ /[0-9!_.]/ ? 0 : 1;
}

sub add_row {
  my ($y, $m, $v) = @_;
  return if $y < $min_year;
  $hist{"report\t$y\t$m"}++ if $ok_report && $m >= $min_match_report;
  $hist{"code2015\t$y\t$m"}++ if $ok_code && $v > $min_volume_code;
}

while (my $line = <STDIN>) {
  chomp $line;
  my $tab = index($line, "\t");
  next if $tab < 0;
  my $w = substr($line, 0, $tab);
  if ($w ne $last_word) {
    $last_word = $w;
    $ok_report = report_ok($w);
    $ok_code = code2015_ok($w);
  }
  next unless $ok_report || $ok_code;
  my @f = split /\t/, substr($line, $tab + 1);
  if (@f == 3 && index($f[0], ',') < 0) {
    add_row(@f);
  } else {
    for my $cell (@f) {
      add_row(split /,/, $cell);
    }
  }
}

for my $k (sort keys %hist) {
  print "$k\t$hist{$k}\n";
}
