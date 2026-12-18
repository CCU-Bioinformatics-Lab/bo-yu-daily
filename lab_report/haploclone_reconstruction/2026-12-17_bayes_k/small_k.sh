#!/bin/bash
# Small-clone test (small_k.py, rule frozen in its docstring) on the original 50 trees; inputs as minalt.sh, K_pair from result_rule_explore.txt.
set -u
cd "$(dirname "$0")"
O=/bip8_disk/boyu114/feature_eval_20261212_data/bayesk_20261217
while read s k0 kp; do echo "$s $kp"; done < result_rule_explore.txt | \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 xargs -P 25 -n 2 sh -c "python3 small_k.py \$0 $O/s\$0/data_hp.alt2.tsv $O/s\$0/run_m2.precluster.tsv \$1 200" > result_small.txt
echo done
