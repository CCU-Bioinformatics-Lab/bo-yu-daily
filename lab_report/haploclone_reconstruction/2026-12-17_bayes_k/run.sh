#!/bin/bash
# 50 balanced trees (page 8), B=60 replicates per model. Output: result.tsv (seed, K_fixed, K_bayes, K_oracle, 2dLL_oracle, CCFs, sizes, trace)
set -u
cd "$(dirname "$0")"
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
printf '%s\n' $SEEDS | OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 xargs -P 25 -I{} python3 bayes_k.py {} 60 > result.tsv 2> run.err
echo done
