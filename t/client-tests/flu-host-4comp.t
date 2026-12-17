#!/usr/bin/env perl
# Tests for flu_host_4comp() in service-scripts/rast2solr.pl.
# The script is not require-safe (it runs main code at file scope), so extract
# the sub's source text and eval it here, then test against the real
# service-scripts/refs/host_mapping parsed the same way readMetadataRefs does.
use strict;
use warnings;
use Test::More;
use File::Basename qw(dirname);
use Cwd qw(abs_path);

my $dir = abs_path(dirname(__FILE__) . '/../..');
my $script = "$dir/service-scripts/rast2solr.pl";
my $refs   = "$dir/service-scripts/refs/host_mapping";

open my $fh, '<', $script or die "cannot read $script: $!";
my $src = do { local $/; <$fh> };
close $fh;

my ($sub_src) = $src =~ /(sub flu_host_4comp \{.*?\n\})/s
    or die "flu_host_4comp not found in $script";
eval $sub_src;
die "eval failed: $@" if $@;

# parse host_mapping like readMetadataRefs: tab-split, store raw + lc + ucfirst-lc keys
my %host_map;
open my $rf, '<', $refs or die "cannot read $refs: $!";
while (my $entry = <$rf>) {
    chomp $entry;
    my ($host_name, @rest) = split /\t/, $entry;
    next unless defined $host_name;
    $host_map{$host_name} = 1;
    $host_map{lc $host_name} = 1;
    $host_map{ucfirst lc $host_name} = 1;
}
close $rf;

# animal hosts -> returned as host
is flu_host_4comp('chicken', \%host_map), 'chicken', 'A/chicken/Brescia/1902 -> host chicken';
is flu_host_4comp('Chicken', \%host_map), 'Chicken', 'case variant A/Chicken/...';
is flu_host_4comp('swine',   \%host_map), 'swine',   'A/swine/... -> host swine';
is flu_host_4comp('duck',    \%host_map), 'duck',    'A/duck/... -> host duck';
is flu_host_4comp(' chicken ', \%host_map), 'chicken', 'surrounding whitespace trimmed';

# human-style locations -> not hosts, caller defaults to Homo sapiens
is flu_host_4comp('Texas', \%host_map), undef, 'A/Texas/50/2012 -> location, not host';
is flu_host_4comp('Brescia', \%host_map), undef, 'unknown token -> not a host';
is flu_host_4comp('GSC_chicken', \%host_map), undef, 'compound token not a bare host key';
is flu_host_4comp('FPV', \%host_map), undef, 'lab name FPV is not a host';

done_testing();
