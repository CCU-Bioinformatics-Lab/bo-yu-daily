#!/bin/bash
# EXTCL dispatcher (autoexp 20261212). args: I O R F
I=$1; O=$2; R=$3; F=$4; C=/bip8_disk/boyu114/main_work/autoexp/20261212
case $F in
  Q8) QUOTA=1 python3 $C/mclust8q.py $I/data_hp.tsv $O ;;                 # A1: T8s search + quota assignment
  O8q) QUOTA=1 ORACLE=$I python3 $C/mclust8q.py $I/data_hp.tsv $O ;;      # A1 oracle + quota
  O8eq) QUOTA=1 ORACLE=$I ORACLE_EM=1 python3 $C/mclust8q.py $I/data_hp.tsv $O ;;
  T8n5) NST=5 python3 $C/mclust8s.py $I/data_hp.tsv $O ;;
  *) [ -x $C/cl_extra.sh ] && bash $C/cl_extra.sh "$@" ;;
esac
