#!/bin/bash
# EXTCL dispatcher for T4: args <in_dir> <out_clusters> <run_dir>; F1m3 = mclust3 on HP data; F0m3 = mclust3 on total reads (nohp.py).
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m3) python3 $B/mclust3.py $I/data_hp.tsv $O ;;
  F0m3) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust3.py $R/nohp.$$.tsv $O ;;
esac
