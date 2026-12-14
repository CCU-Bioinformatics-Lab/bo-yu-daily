#!/bin/bash
N=/bip8_disk/boyu114/autoexp_20261212b_data; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
until grep -q '^done' $R/jobs/k5o.log 2>/dev/null; do sleep 60; done
ours() { W=$1; [ -s $W/ours/x_map.nwk ] || timeout 3600 python3 -W ignore $R/restart/ours.py $W/in $W/ours --soft --ksel joint --pi-iters 5 > $W/ours.log 2>&1; }
export -f ours; export N R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in $(seq 801 920); do echo $N/mixk/s$s; done | xargs -P 20 -I{} bash -c 'ours {}'
echo done
