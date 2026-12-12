#!/bin/bash
# Baseline + noise (autoexp 20261212): 3 seed groups x 40/100x x purity 0.7/0.9; T8s T9s F0b O8 O8e T8n5 (NST 5 variant for T).
C=/bip8_disk/boyu114/main_work/autoexp/20261212
export DESIGN=/bip8_disk/boyu114/autoexp_20261212_data/designs/R_SEED.tsv EXTCL='NST=5 python3 '$C'/mclust8s.py $1/data_hp.tsv $2'
for off in 1000 1100 1200; do for cov in 100 40; do for p in 0.7 0.9; do
  COV=$cov PAR=${PAR:-40} bash $C/run_cl2.sh e_c${cov}_p${p}_o$off $off "--cn-contiguous --constant-multiplicity false --read-length 20000 --snvs-per-mb 5 --min-tumour-purity $p --max-tumour-purity $p" "T8s T9s F0b O8 O8e T8n5"
done; done; done
