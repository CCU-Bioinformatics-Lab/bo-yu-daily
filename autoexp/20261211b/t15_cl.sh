#!/bin/bash
# EXTCL for T15: F1m8 = mclust8 on HP data; F0m8 = mclust8 on total reads.
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m8) python3 $B/mclust8.py $I/data_hp.tsv $O ;;
  F0m8) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust8.py $R/nohp.$$.tsv $O; rm -f $R/nohp.$$.tsv ;;
esac
