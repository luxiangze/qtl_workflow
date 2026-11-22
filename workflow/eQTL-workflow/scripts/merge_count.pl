#!/usr/bin/env perl
# Vendored from eQTL-10cc872 (Meiyuan Ji, Clark lab, MIT License).
use strict;
use warnings;

use File::Basename;

my $indir=shift;
my @rsem_files = @ARGV ? @ARGV : `ls $indir/*.count.txt`;

main: {

   my @name=@rsem_files;
   for(my $i=0;$i<@rsem_files;$i++){
        chomp $name[$i];
        $name[$i]=basename($name[$i]);
        $name[$i]=~s/.count.txt$//;
   }

   my %data;
    
   foreach my $file (@rsem_files) {        
	open (my $fh, $file) or die "Error, cannot open file $file";
	while (<$fh>) {
            chomp;
            last if(/no_feature/);
            my ($acc,$count,) = split(/\t/);
            $data{$acc}->{$file} = $count;
        }
        close $fh;
    }

my @filenames = @rsem_files;
foreach my $file (@filenames) {
	$file = basename($file);
}

print "geneID"; 
print join("\t", "", @name) . "\n";
foreach my $acc (keys %data) {
        
	print "$acc";

        foreach my $file (@rsem_files) {
            my $count = $data{$acc}->{$file};
            unless (defined $count) {
                $count = "NA";
            }
            print "\t$count";
        }
        
        print "\n";
}
    exit(0);
}

