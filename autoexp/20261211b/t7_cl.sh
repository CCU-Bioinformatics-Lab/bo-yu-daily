#!/bin/bash
# EXTCL for T7: F1m4 = mclust4 (segment-state aware) on HP data; F0m4 = same on total reads (nohp.py).
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m4) python3 $B/mclust4.py $I/data_hp.tsv $O ;;
  F0m4) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust4.py $R/nohp.$$.tsv $O; rm -f $R/nohp.$$.tsv ;;
esac
