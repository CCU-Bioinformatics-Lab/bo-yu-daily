#!/bin/bash
# T7: segment-state-aware clustering (mclust4) vs mclust2/F1/F0b. Inputs re-simulated with convert4 (adds seg_* columns; counts identical).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t7_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
declare -A CN=( [submod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true" )
FE="F0b F1 F0m2 F1m2 F0m4 F1m4"
for c in subwgd subloh submod; do for p in 0.3 0.5 0.7 0.9; do
  DSIM=/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_cn4 GRID=t7 PAR=20 bash $B/run_g5.sh ${c}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "$FE"
done; done
for d in E0_control E1_subclone_gain E2_subclone_cnloh E3_sibling_cnloh_AB E4_subclone_wgd E5_clonal_wgd_subclone_loss; do for p in 0.3 0.5 0.7 0.9; do
  DESIGN=$B/designs/$d.tsv GRID=t7 PAR=20 bash $B/run_g5.sh ${d%%_*}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p" "$FE"
done; done
