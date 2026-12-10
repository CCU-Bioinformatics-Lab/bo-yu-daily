#!/bin/bash
# Probe 8: clean carried-HP ref at high hVAF, then haploclone HP path. usage: run_clean.sh <src_obs_dir> <out_dir>
set -u
H=/bip8_disk/boyu114/autoexp_20261210b_data/bin/haploclone_base; src=$1; out=$2; mkdir -p $out/work
for w in $src/work/t*; do
  t=$(basename $w); o=$out/work/$t; mkdir -p $o/in
  cp $w/in/truth_tree.tsv $w/in/truth.tsv $o/in/
  python3 /bip8_disk/boyu114/main_work/autoexp/20261210b/bold/clean_leak.py $w/in/data_hp.tsv $o/in/data_hp.tsv 2>> $out/clean.log
  echo "$H run -i $o/in/data_hp.tsv -o $o/run -d binomial -b 1000 -n 3000 --seed 1 >/dev/null 2>&1 && $H map -i $o/run -o $o/map.tsv -t $o/map.nwk >/dev/null 2>&1"
done | xargs -P 3 -I{} bash -c '{}'
echo CLEAN_DONE
