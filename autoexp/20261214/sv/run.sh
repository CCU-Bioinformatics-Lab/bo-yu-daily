#!/bin/bash
# Second line end-to-end: ontbadf (bad reads dropped) with --n-sv N; arms: sc7 (SNVs only, same data) vs sc7sv (SV markers + SV-SNV links; SV rows stripped before scoring).
# usage: bash run.sh <N>   setting name ontbadf_sv<N>
set -u
N=$1; S=ontbadf_sv$N; D=/bip8_disk/boyu114/autoexp_20261214_data/tune; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b; X=$R/autoexp/20261214
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/sv/in/pairs.tsv ] || { $B/diplosim_bad --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --n-sv $N \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null && python3 $X/sv/add_sv.py $W >> $W/work/sv.log; }; }
sc7() { W=$D/$S/s$1; [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL
  [ -s $W/sc7sv_map.nwk ] || { mkdir -p $W/sv/work; SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W/sv 0.014 > $W/sv/work/sc7.log 2>&1 &&
    grep -v -P '^sv\d+\t' $W/sv/sc7_map.tsv > $W/sc7sv_map.tsv && cp $W/sv/sc7_map.nwk $W/sc7sv_map.nwk || echo s$1 svFAIL; }; }
export -f kof sim sc7; export D B R Y X S N OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 20 -I{} bash -c 'sim {}'
seq 3001 3120 | xargs -P 12 -I{} bash -c 'sc7 {}'
echo done
