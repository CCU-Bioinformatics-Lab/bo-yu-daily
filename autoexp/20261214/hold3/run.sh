#!/bin/bash
# H3 third holdout (Rv reference-calibrated 4.72): seeds 9121-9240, ontbadf + HG008-calibrated site-level overdispersion (diplosim sitedisp-20261214 0368d4b:
# --site-error-disp 6 --depth-disp 0.2). Arms: sc7, a4, a5 (frozen), E=0.016 eps=0.014 as ontbadf. usage: bash run.sh
set -u
S=hsdf; D=/bip8_disk/boyu114/autoexp_20261214_data/hold3; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b; X=$R/autoexp/20261214
kof() { o=$(( $1 - 9121 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_sd --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2 \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
arms() { W=$D/$S/s$1
  [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL
  [ -s $W/a5_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $X/a5/sc7cbsz_na.py $W 0.014 > $W/work/a5.log 2>&1 || echo s$1 a5FAIL
  [ -s $W/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7c.log 2>&1 || echo s$1 a7cFAIL; }
export -f kof sim arms; export D B R Y X S OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 9121 9240 | xargs -P 20 -I{} bash -c 'sim {}'
seq 9121 9240 | xargs -P 8 -I{} bash -c 'arms {}'
echo done
