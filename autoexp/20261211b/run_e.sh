#!/bin/bash
# Main line stage 2b: E-set designs (separated CCFs) x purity 0.3-0.9, seeds 101-120 (101-110 tuning, 111-120 held-out).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b
for d in E0_control E1_subclone_gain E2_subclone_cnloh E3_sibling_cnloh_AB E4_subclone_wgd E5_clonal_wgd_subclone_loss; do for p in 0.3 0.5 0.7 0.9; do
  DESIGN=$B/designs/$d.tsv GRID=design PAR=20 bash $B/run_g3.sh ${d%%_*}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p" "F0b F1 F0m2 F1m2"
done; done
