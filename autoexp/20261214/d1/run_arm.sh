#!/bin/bash
# D1b: oracle arms orc / orcfix on a tuning setting. usage: bash run_arm.sh <setting> <E> <eps>
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$2
seq 3001 3120 | xargs -P 15 -I{} bash -c "[ -s $D/s{}/orcfix_map.nwk ] || python3 $X/d1/oracle_arm.py $D/s{} $3 > /dev/null 2>&1 || echo s{} FAIL"
echo done
