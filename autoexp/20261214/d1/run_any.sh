#!/bin/bash
# D1 for any arm: usage bash run_any.sh <setting> <arm> <E> <eps>  -> <setting>/d1_<arm>.tsv
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$3 ARM=$2
seq 3001 3120 | xargs -P 12 -I{} bash -c "python3 $X/d1/oracle_any.py $D/s{} $4 2>/dev/null || echo 's{} FAIL'" > $D/d1_$2.tsv
echo done
