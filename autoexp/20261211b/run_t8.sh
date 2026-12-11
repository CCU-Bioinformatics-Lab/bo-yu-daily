#!/bin/bash
# T8: fractional-mean-CN clustering (mclust5) on held-out random trees (o200, o300) and with --constant-multiplicity false
# (truncal SNVs may sit inside subclonal CN events, verify_2 artefact), random trees o200 + designs E1-E3.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t8_cl.sh \$1 \$2 \$3" CONV=$B/convert4.py
declare -A CN=( [submod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true" )
FE="F0b F1 F0m2 F1m2 F0m5 F1m5"; DS=/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_cn4
for O in 200 300; do for c in subloh submod subwgd; do for p in 0.3 0.5 0.7 0.9; do
  DSIM=$DS GRID=t8 PAR=20 bash $B/run_g5.sh ${c}_p${p}_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "$FE"
done; done; done
for c in subloh submod; do for p in 0.3 0.5 0.7 0.9; do
  DSIM=$DS GRID=t8 PAR=20 bash $B/run_g5.sh ${c}cmf_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]} --constant-multiplicity false" "$FE"
done; done
for d in E1_subclone_gain E2_subclone_cnloh E3_sibling_cnloh_AB; do for p in 0.5 0.7 0.9; do
  DESIGN=$B/designs/$d.tsv GRID=t8 PAR=20 bash $B/run_g5.sh ${d%%_*}cmf_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p --constant-multiplicity false" "$FE"
done; done
