#!/bin/bash
# Re-run haploclone with --hp-data on existing X1 inputs (same truth, same reads). usage: rerun_hp.sh <src_obs_dir> <out_dir>
set -u
H=/bip8_disk/boyu114/autoexp_20261210b_data/bin/haploclone_base
src=$1; out=$2; mkdir -p $out/work
for w in $src/work/t*; do n=${w##*/t}; [ "$n" -lt 30 ] && continue
  t=$(basename $w); o=$out/work/$t; mkdir -p $o
  echo "$H run -i $w/in/data_hp.tsv -o $o/run -d binomial -b 1000 -n 3000 --seed 1 >/dev/null 2>&1 && $H map -i $o/run -o $o/map.tsv -t $o/map.nwk >/dev/null 2>&1; ln -sfn $w/in $o/in"
done | xargs -P 5 -I{} bash -c '{}'
echo HP_DONE
