#!/bin/bash
# B1 on one set: two seeds, then K files (k_b1.txt) and score. usage: bash go.sh <set> <noise.npz (absolute)>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NOISE=$2; cd $(dirname "$(readlink -f "$0")"); O=/bip8_disk/boyu114/autoexp_20261218_data/b1_out/$1; mkdir -p $O
for r in 0 1; do REP=$r python3 run.py $1 $O/r$r 2000 6 1 1 1; done
python3 score.py $1 $O/r0,$O/r1 -v > $O/score.txt; grep -c . $O/score.txt; echo "DONE $1"
