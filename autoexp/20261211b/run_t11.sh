#!/bin/bash
# T11 diagnostic: is clonal-WGD failure an information limit? E5 (clonal WGD + C4 loss) and E0 at 40/100/200x, purity 0.5-0.9.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t9_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
for cov in 100 200 40; do for d in E5_clonal_wgd_subclone_loss E0_control; do for p in 0.5 0.7 0.9; do
  DESIGN=$B/designs/$d.tsv COV=$cov GRID=t11 PAR=20 bash $B/run_g5.sh ${d%%_*}_c${cov}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p" "F0b F1m7 F0m7"
done; done; done
