#!/bin/bash
# T17: clonal-WGD depth curve for the multiplicity model: E5 seeds 201-220 at 60/80/150x, purity 0.7/0.9; F1m8 (HP) vs F0m9 (no HP, fair).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t17_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
for cov in 60 80 150; do for p in 0.9 0.7; do
  DESIGN=$B/designs/E5_clonal_wgd_subclone_loss.tsv COV=$cov GRID=t17 PAR=30 bash $B/run_g5.sh E5_c${cov}_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p" "F1m8 F0m9"
done; done
for c in 100 200; do for p in 0.9 0.7; do GRID=t16 PAR=30 bash $B/run_g5.sh E5_c${c}_p${p}_o200 200 "unused" "F0m9"; done; done
