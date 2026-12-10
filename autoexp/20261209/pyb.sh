#!/bin/bash
# Python 分群原型批次：pyb.sh SCRIPT IN_DIR OUT_DIR S0 S1 [script 參數...]
set -u
S=$1; IN=$2; OUT=$3; S0=$4; S1=$5; shift 5; X="$*"
mkdir -p $OUT; export S IN OUT X OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
seq $S0 $S1 | xargs -P ${PAR:-20} -I{} bash -c '[ -f $IN/in{}/data_hp.tsv ] || exit 0; python3 $S $IN/in{}/data_hp.tsv $OUT/clusters_s{}.tsv $X > $OUT/r_s{}.log 2>&1'
python3 autoexp/20261208b/score_clusters.py $IN $OUT $S0 $S1 $OUT/score.tsv > $OUT/score.txt 2>&1
echo pyb done $OUT
