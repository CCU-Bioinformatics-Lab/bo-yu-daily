#!/bin/bash
# usage: batch.sh SCRIPT OUT_DIR IN_DIR SEED_FROM SEED_TO   (extra flags via FLAGS; parallel PAR, default 20)
S=$1; D=$2; IN=$3; mkdir -p $D; : > $D/precluster.txt
seq $4 $5 | xargs -P ${PAR:-20} -I{} bash -c 'echo "{} $(OPENBLAS_NUM_THREADS=1 python3 '"$S"' '"$FLAGS"' '"$IN"'/in{}/data_hp.tsv '"$D"'/clusters_s{}.tsv 2>&1)" >> '"$D"'/precluster.txt'
