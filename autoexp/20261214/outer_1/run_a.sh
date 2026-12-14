#!/bin/bash
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$2
seq 3001 3120 | xargs -P 12 -I{} bash -c "[ -s $D/s{}/orcfitsz_map.nwk ] || python3 $X/outer_1/probe_a.py $D/s{} $3 > /dev/null 2>&1 || echo s{} FAIL"
echo done
