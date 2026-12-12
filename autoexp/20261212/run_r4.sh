#!/bin/bash
# R4: main-line model (mclust8b = mclust8s/8q + BOOT=40 bootstrap-chosen assignment bias); all offsets, phi noise 0 / 0.03.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; B=/bip8_disk/boyu114/autoexp_20261212_data; export OMP_NUM_THREADS=1
for o in 1000 1100 1200; do for c in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do for n in 0 0.03; do W=$B/restart_r1/${c}_o$o/n$n; mkdir -p $W/B8/clusters
  for s in $(seq $((o+1)) $((o+20))); do
    echo "[ -s $W/B8/clusters/clusters_s$s.tsv ] || BOOT=40 python3 $C/mclust8b.py $W/in/in$s/data_hp.tsv $W/B8/clusters/clusters_s$s.tsv 2>/dev/null"
  done; done; done; done | xargs -P 60 -I{} bash -c "{}"
echo r4_done
