#!/bin/bash
# 預先分群批次：pre.sh HC IN_DIR OUT_DIR S0 S1 [haploclone 旗標...]；每棵樹一個程序，PAR 個同時
set -u
HC=$1; IN=$2; OUT=$3; S0=$4; S1=$5; shift 5; X="$*"
mkdir -p $OUT; export HC IN OUT X RAYON_NUM_THREADS=${THREADS:-4}
seq $S0 $S1 | xargs -P ${PAR:-10} -I{} bash -c '[ -f $IN/in{}/data_hp.tsv ] || exit 0; $HC run -i $IN/in{}/data_hp.tsv $X -o $OUT/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/r_s{}.log 2>&1; ln -sf r_s{}.precluster.tsv $OUT/clusters_s{}.tsv'
echo pre done $OUT
