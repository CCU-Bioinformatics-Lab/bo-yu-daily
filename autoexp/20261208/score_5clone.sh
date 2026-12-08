#!/bin/bash
# Score 5-clone runs: pre-cluster (seeds 1,2) and A1 (seed 1, whatever has finished). Run from repo root.
H=/bip8_disk/boyu114/autoexp_20261208_holdout/work5
for m in pre a1; do
  D=$PWD/autoexp/20261208/run_5clone_$m; W=$D/score_work; mkdir -p $W
  for s in $(seq 201 220); do ln -sf $H/in$s $W/in$s; done
  if [ $m = pre ]; then for s in $(seq 201 220); do for h in 1 2; do for e in nwk tsv; do ln -sf $D/run_s${s}_h${h}_map.$e $W/run_s${s}_pre_h${h}_map.$e; done; done; done
  else for f in $D/run_s*_a1_h1_map.nwk; do [ -e "$f" ] || continue; b=$(basename $f .nwk); ln -sf $f $W/$b.nwk; ln -sf $D/$b.tsv $W/$b.tsv; done; fi
  python3 lab_report/haploclone_reconstruction/2026-11-20_pure_tumor_baseline/score_shape.py $W $D/score >/dev/null 2>&1
  echo "== $m"; cat $D/score/summary.tsv
done
