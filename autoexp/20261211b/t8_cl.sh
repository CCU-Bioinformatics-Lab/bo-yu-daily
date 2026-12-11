#!/bin/bash
# EXTCL for T8: F1m5 = mclust5 (mclust2 with fractional mean per-HP CN a(1-phi)+b*phi) on HP data; F0m5 = same, total reads (nohp.py).
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m5) python3 $B/mclust5.py $I/data_hp.tsv $O ;;
  F0m5) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust5.py $R/nohp.$$.tsv $O; rm -f $R/nohp.$$.tsv ;;
esac
