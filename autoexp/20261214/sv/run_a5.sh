#!/bin/bash
# Second line with the current best method A5 (A4 + size labels): arms a5 (SNVs only) vs a5sv (SV markers + SV-SNV links; SV rows stripped). usage: bash run_a5.sh <N>
N=$1; D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbadf_sv$N; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.016 D X
f() { W=$D/s$1
  [ -s $W/a5_map.nwk ] || timeout 3600 python3 $X/a5/sc7cbsz_na.py $W 0.014 > $W/work/a5.log 2>&1 || echo s$1 FAIL
  [ -s $W/a5sv_map.nwk ] || { timeout 3600 python3 $X/a5/sc7cbsz_na.py $W/sv 0.014 > $W/sv/work/a5.log 2>&1 &&
    grep -v -P '^sv\d+\t' $W/sv/a5_map.tsv > $W/a5sv_map.tsv && cp $W/sv/a5_map.nwk $W/a5sv_map.nwk || echo s$1 svFAIL; }; }
export -f f
seq 3001 3120 | xargs -P ${P:-8} -I{} bash -c 'f {}'
echo done
