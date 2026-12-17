#!/bin/bash
# User 2026-12-17: filter like a caller (total alt >= 2), then recount clusters. Same 50 trees.
# 1) data_hp.alt2.tsv = data_hp.tsv rows with alt_counts >= 2
# 2) haploclone current pre-clustering (exp/precluster-ktest binary, default alpha 0.05 / 40 bootstraps; MCMC 1 iteration, only the
#    pre-cluster file is used, as 2026-12-15_ccf_gap_limit/run.sh)
# 3) oracle_filt.py: truth = clones with >= 5 phased SNVs left after the filter; oracle = true params vs best (K-1) fit, Bayes rule
set -u
cd "$(dirname "$0")"
D=/bip8_disk/boyu114/feature_eval_20261212_data; O=$D/bayesk_20261217
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { s=$1; W=$O/s$s; mkdir -p $W
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="alt_counts")c=i; print; next} $c>=2' $D/pairs/s$s/in/data_hp.tsv > $W/data_hp.alt2.tsv
  OMP_NUM_THREADS=1 $D/bin/haploclone_ktest --hp-mode base run -i $W/data_hp.alt2.tsv -o $W/run -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/run.log 2>&1
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 oracle_filt.py $s $W/data_hp.alt2.tsv $W/run.precluster.tsv 60; }
export -f one; export D O
printf '%s\n' $SEEDS | xargs -P 25 -I{} bash -c 'one {}' > result_alt2.tsv 2> run_alt2.err
echo done
