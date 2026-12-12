#!/bin/bash
# R3: free-centre EM+BIC (ccfmix2 default mode) with and without bootstrap aw; tuning o1000, phi noise 0 and 0.03.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; B=/bip8_disk/boyu114/autoexp_20261212_data; export OMP_NUM_THREADS=1
for c in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do for n in 0 0.03; do W=$B/restart_r1/${c}_o1000/n$n; mkdir -p $W/R3/clusters $W/R3f/clusters
  for s in $(seq 1001 1020); do
    echo "[ -s $W/R3/clusters/clusters_s$s.tsv ] || python3 $C/restart/ccfmix2.py $W/in/in$s $W/R3/clusters/clusters_s$s.tsv boot=40 2>/dev/null"
    echo "[ -s $W/R3f/clusters/clusters_s$s.tsv ] || python3 $C/restart/ccfmix2.py $W/in/in$s $W/R3f/clusters/clusters_s$s.tsv 2>/dev/null"
  done; done; done | xargs -P 40 -I{} bash -c "{}"
echo r3_done
