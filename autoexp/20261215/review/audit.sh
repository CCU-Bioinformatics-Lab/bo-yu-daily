#!/bin/bash
# Integrity audit: rerun M2b (and A7) from a clean worktree on 6 holdout-H2 trees, copying inputs to the audit dir; compare outputs.
A=/bip8_disk/boyu114/autoexp_20261215_data/audit; D=/bip8_disk/boyu114/autoexp_20261215_data/sets/hold2; WT=$A/wt
export OMP_NUM_THREADS=1 SC7_E=0.016 A7_RV=4.72 M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8
for s in 9361 9370 9401 9415 9441 9455; do
  W=$A/hold2/s$s; mkdir -p $W/work; cp -r $D/s$s/in $W/
  A7_ARM=m2b python3 $WT/autoexp/20261215/m2/m2b.py $W 0.014 > $W/work/m2b.log 2>&1 &
done; wait
for s in 9361 9370 9401 9415 9441 9455; do
  for f in m2b_map.tsv m2b_map.nwk; do cmp -s $A/hold2/s$s/$f $D/s$s/$f && echo "s$s $f IDENTICAL" || echo "s$s $f DIFFERENT"; done
done
