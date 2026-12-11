#!/bin/bash
# T16 validation of T15 (mclust8) on unseen seeds: E5 design seeds 201-220 at 100/200x; random clonal WGD (cnwgd, cnwgdL) o200 at 200x;
# plus F1m8 on T14 subclonal-WGD grids. purity 0.7/0.9 (E5 also 0.5).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t15_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
DS=/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_cn4
for cov in 200 100; do for p in 0.9 0.7 0.5; do
  DESIGN=$B/designs/E5_clonal_wgd_subclone_loss.tsv COV=$cov GRID=t16 PAR=25 bash $B/run_g5.sh E5_c${cov}_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p" "F0b F1 F0m8 F1m8"
done; done
for c in cnwgd cnwgdL; do for p in 0.9 0.7; do
  X="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true"; [ $c = cnwgdL ] && X="$X --post-wgd-loss 0.3"
  DSIM=$DS COV=200 GRID=t16 PAR=25 bash $B/run_g5.sh ${c}_c200_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p $X" "F0b F1 F0m8 F1m8"
done; done
for W in /bip8_disk/boyu114/autoexp_20261211b_data/t14/*; do n=$(basename $W); GRID=t14 PAR=25 bash $B/run_g5.sh $n ${n##*_o} "unused" "F1m8"; done
