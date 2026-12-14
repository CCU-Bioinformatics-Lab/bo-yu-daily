#!/bin/bash
# SC7 on n2/oracle (HP mis-tag only) tune2 trees: E estimated per tree by est_e.py. usage: bash run_oracle.sh
D=/bip8_disk/boyu114/autoexp_20261213b_data/n2/oracle; P=/bip8_disk/boyu114/main_work/autoexp/20261213b
one() { W=$1; E=$(python3 $P/r3/est_e.py $W); SC7_E=$E OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 $P/r3/sc7_na.py $W 0 > $W/work_sc7.log 2>&1; echo "$W $E"; }
export -f one; export P
for s in $(seq 3001 3120); do echo $D/s$s; done | xargs -P 25 -I{} bash -c 'one {}'
echo done
