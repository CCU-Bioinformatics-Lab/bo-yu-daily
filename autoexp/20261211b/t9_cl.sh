#!/bin/bash
# EXTCL for T9: F1m7 = mclust7 on HP data; F0m7 = mclust7 on total reads.
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m7) python3 $B/mclust7.py $I/data_hp.tsv $O ;;
  F0m7) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust7.py $R/nohp.$$.tsv $O; rm -f $R/nohp.$$.tsv ;;
esac
