#!/bin/bash
# 偵測試算用 diplosim 樹：n = 6..15 各 300 棵，--n-snv 1000（固定參數），seed = n*100000 + 50000 + i（和 gen_diplosim.sh 不重疊）
BIN=/bip8_disk/boyu114/autoexp_20261209_data/bin/diplosim_main
W=/bip8_disk/boyu114/main_work/autoexp/20261209/tracerx_depth/work
mkdir -p $W/detect
for n in $(seq 6 15); do
  for i in $(seq 1 300); do
    s=$((n*100000+50000+i)); t=$W/tmp_detect
    $BIN --n-clones $n --n-snv 1000 --coverage 40 --seed $s --out $t >/dev/null 2>&1 || echo "fail n=$n s=$s"
    cp $t/diplosim_treeedges.tsv $W/detect/n${n}_s${s}.edges.tsv
    cp $t/diplosim_cloneprops.tsv $W/detect/n${n}_s${s}.props.tsv
  done
done
