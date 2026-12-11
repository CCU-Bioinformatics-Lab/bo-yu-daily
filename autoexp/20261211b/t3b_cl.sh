#!/bin/bash
# EXTCL for T3b: F1m2sr<f> = phase_block.py 0.<f> (share of SNVs unphased) then mclust2 (unphased SNVs use total reads).
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211
f=${F#F1m2sr}; python3 $A/phase_block.py 0.$f $I/data_hp.tsv $R/hp.$$.tsv && python3 $A/mclust2.py $R/hp.$$.tsv $O; rm -f $R/hp.$$.tsv
