#!/bin/bash
# 嘗試 1 用在真實資料（不給外部 ρ）
B=autoexp/20261209; R=/bip8_disk/boyu114/autoexp_20261208b_data; export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
python3 $B/precluster_jointrho.py $R/hg008_real/data_hp.tsv $B/run_try1_real/hg008_clusters.tsv > $B/run_try1_real/hg008.log 2>&1 &
python3 $B/precluster_jointrho.py $R/hcc1395_real/data_hp.tsv $B/run_try1_real/hcc1395_clusters.tsv > $B/run_try1_real/hcc1395.log 2>&1 &
wait; echo real done
