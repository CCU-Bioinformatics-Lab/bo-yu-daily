#!/bin/bash
# Outer 3 / A: exhaustive tree enumeration (restart soft model, m7/ours_fixed.py) with TRUE clusters kept (--keep-labels, --pi-iters 0)
# vs haploclone sampler with true clusters (orp). Arm 'oen'. 3-clone c20d5, c100d5, c100d25 tuning; 5-clone k5 c100d25 tuning.
N=/bip8_disk/boyu114/autoexp_20261212b_data; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
one() { W=$1; [ -s $W/oen/x_map.nwk ] && return 0
  [ -s $W/oracle.tsv ] || awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv
  timeout 3000 python3 -W ignore $R/m7/ours_fixed.py $W/in $W/oen --soft --pi-iters 0 --init-clusters $W/oracle.tsv --keep-labels > $W/oen.log 2>&1; }
export -f one; export N R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TUNE="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
{ for c in c20d5 c100d5 c100d25; do for s in $TUNE; do echo $N/g1/$c/s$s; done; done; for s in $(seq 601 650); do echo $N/k5/c100d25/s$s; done; } | xargs -P 25 -I{} bash -c 'one {}'
echo done
