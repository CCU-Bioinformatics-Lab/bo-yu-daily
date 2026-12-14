#!/bin/bash
# D1: search vs scoring oracle on tuning set ONT (SC7 objective at truth vs at SC7 output). usage: bash run.sh <setting> <E> <eps>
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$2
seq 3001 3120 | xargs -P 20 -I{} bash -c "python3 $X/d1/oracle.py $D/s{} $3 2>/dev/null || echo 's{} FAIL'" > $D/d1_oracle.tsv
echo done
