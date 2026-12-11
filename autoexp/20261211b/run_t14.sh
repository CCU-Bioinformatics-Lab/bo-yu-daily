#!/bin/bash
# T14: subclonal WGD at 40/100/200x (random subwgd o200, E4 design C2 WGD), purity 0.7/0.9; F0b F1 F0m7 F1m7.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t9_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
SW="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true"
for cov in 100 200; do for p in 0.7 0.9; do
  DSIM=/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_cn4 COV=$cov GRID=t14 PAR=20 bash $B/run_g5.sh subwgd_c${cov}_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p $SW" "F0b F1 F0m7 F1m7"
  DESIGN=$B/designs/E4_subclone_wgd.tsv COV=$cov GRID=t14 PAR=20 bash $B/run_g5.sh E4_c${cov}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p" "F0b F1 F0m7 F1m7"
done; done
