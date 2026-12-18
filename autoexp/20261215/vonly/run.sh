#!/bin/bash
# VAF-only A7 on an existing set: copy in/ with pairs.tsv reduced to one zero-count row (as c2/run2.sh), run A7 (arm a7c) in <set>_v.
# usage: bash run.sh <set> <seed0> [parallel]
set -u
S=$1; S0=$2; P=${3:-30}; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; X=/bip8_disk/boyu114/main_work/autoexp/20261214
one() { W=$D/$S/s$1; V=$D/${S}_v/s$1; mkdir -p $V/work $V/in; cp $W/in/*.tsv $V/in/
  { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==2{printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3}' $W/in/pairs.tsv; } > $V/in/pairs.tsv
  [ -s $V/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $V 0.014 > $V/work/a7c.log 2>&1 || echo s$1 FAIL; }
export -f one; export S D X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq $S0 $(( S0 + 119 )) | xargs -P $P -I{} bash -c 'one {}'
echo done
