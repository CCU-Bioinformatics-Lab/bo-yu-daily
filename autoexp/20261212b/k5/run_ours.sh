#!/bin/bash
# ours (restart method, v6b settings) on 5-clone trees: tuning c100d25/c20d5 (601-650) and holdout c100d25h (701-800, after it exists).
N=/bip8_disk/boyu114/autoexp_20261212b_data; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
ours() { W=$1; [ -s $W/ours/x_map.nwk ] || timeout 3600 python3 -W ignore $R/restart/ours.py $W/in $W/ours --soft --ksel joint --pi-iters 5 > $W/ours.log 2>&1; }
export -f ours; export N R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{ for c in c100d25 c20d5; do for s in $(seq 601 650); do echo $N/k5/$c/s$s; done; done; } | xargs -P 10 -I{} bash -c 'ours {}'
until grep -q 'all done' $R/jobs/k5h.log 2>/dev/null; do sleep 30; done
for s in $(seq 701 800); do echo $N/k5/c100d25h/s$s; done | xargs -P 20 -I{} bash -c 'ours {}'
echo done
