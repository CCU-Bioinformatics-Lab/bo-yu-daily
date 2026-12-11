#!/bin/bash
# EXTCL for T17: F1m8 = mclust8 (HP); F0m9 = mclust9 on total reads (nohp.py), fair no-HP multiplicity cap.
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b
case $F in
  F1m8) python3 $B/mclust8.py $I/data_hp.tsv $O ;;
  F0m9) python3 $A/nohp.py $I/data_hp.tsv $R/nohp.$$.tsv && python3 $B/mclust9.py $R/nohp.$$.tsv $O; rm -f $R/nohp.$$.tsv ;;
esac
