#!/bin/bash
# R5: soft anchors (merge phi < 0.08, anchored centres move within +-0.06) + bootstrap aw; all offsets, noise 0 / 0.03.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; B=/bip8_disk/boyu114/autoexp_20261212_data; export OMP_NUM_THREADS=1
for o in 1000 1100 1200; do for c in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do for n in 0 0.03; do W=$B/restart_r1/${c}_o$o/n$n; mkdir -p $W/R5/clusters
  for s in $(seq $((o+1)) $((o+20))); do
    echo "[ -s $W/R5/clusters/clusters_s$s.tsv ] || python3 $C/restart/ccfmix2.py $W/in/in$s $W/R5/clusters/clusters_s$s.tsv mode=anch2 dir=3 boot=40 merge=0.08 soft=0.06 2>/dev/null"
  done; done; done; done | xargs -P 60 -I{} bash -c "{}"
echo r5_done
