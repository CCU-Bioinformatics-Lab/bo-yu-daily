#!/bin/bash
# EXTCL for T13: F1m7n<sd*100> = segnoise (phi sd, miss prob 0.1) then mclust7 on HP data.
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); B=/bip8_disk/boyu114/main_work/autoexp/20261211b
sd=0.${F#F1m7n}; python3 $B/segnoise.py $I/data_hp.tsv $R/n.$$.tsv $sd 0.1 && python3 $B/mclust7.py $R/n.$$.tsv $O; rm -f $R/n.$$.tsv
