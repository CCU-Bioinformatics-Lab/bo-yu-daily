#!/bin/bash
# diplosim 真值樹：n = 5..30 每個 300 棵；seed = n*100000 + i（不重疊）
BIN=/bip8_disk/boyu114/autoexp_20261209_data/bin/diplosim_main
W=/bip8_disk/boyu114/main_work/autoexp/20261209/tracerx_depth/work
mkdir -p $W/trees
for n in $(seq 5 30); do
  for i in $(seq 1 300); do
    s=$((n*100000+i)); t=$W/tmp_run
    $BIN --n-clones $n --n-snv 200 --coverage 40 --seed $s --out $t >/dev/null 2>&1 || echo "fail n=$n s=$s"
    cp $t/diplosim_treeedges.tsv $W/trees/n${n}_s${s}.tsv
  done
done
