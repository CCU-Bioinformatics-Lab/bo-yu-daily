#!/bin/bash
# R4: frozen r3/sc7.py (md5 ad6ed5b3) on PacBio set <name> (lab|all); E = 0.004 (G1 PacBio germline), eps = 0.003 (C3 PacBio,
# >= 1-alt denominator, same convention as the ONT run's 0.032). usage: bash run_sc7.sh <name>
set -eu; D=/bip8_disk/boyu114/autoexp_20261213b_data/real_pb; W=$D/sc7_$1_e0.003; mkdir -p $W; ln -sfn $D/$1/in $W/in
SC7_E=0.004 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 /bip8_disk/boyu114/main_work/autoexp/20261213b/r3/sc7.py $W 0.003
