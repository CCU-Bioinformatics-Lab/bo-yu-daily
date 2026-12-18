#!/bin/bash
# Realistic site-noise variant (X3): diplosim siteout-20261215 2e7920c (bin/diplosim_so), --site-error-disp 2 --site-error-outlier-frac 0.013 (rate 0.4) instead of --site-error-disp 2 --site-error-outlier-frac 0.013; arms A7 + M2. Base runs (autoexp 20261215): same data setting as autoexp/20261214 H3 (hsdf): ontbadf + site-level overdispersion
# (diplosim readseed-20261214 06d05a7 = sitedisp + --read-seed; default output of the extra flag off).
# usage: bash run.sh <set_name> <seed0>    e.g.  tune 3001  |  hold 9241   (seed0..seed0+119; K 3/4/5 x 40)
# Arms: sc7 (autoexp/20261213b/r3/sc7_na.py), a7c (autoexp/20261214/a7/sc7od_na.py, Rv 4.72). E 0.016, eps 0.014.
set -u
S=$1; S0=$2; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b; X=$R/autoexp/20261214
kof() { o=$(( $1 - S0 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_so --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 2 --site-error-outlier-frac 0.013 --depth-disp 0.2 \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
arms() { W=$D/$S/s$1
  [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL
  [ -s $W/m2_map.nwk ] || A7_RV=4.72 A7_ARM=m2 SC7_E=0.016 timeout 3600 python3 $R/autoexp/20261215/m2/m2.py $W 0.014 > $W/work/m2.log 2>&1 || echo s$1 m2FAIL
  [ -s $W/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7c.log 2>&1 || echo s$1 a7cFAIL; }
export -f kof sim arms; export D B R Y X S S0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq $S0 $(( S0 + 119 )) | xargs -P 30 -I{} bash -c 'sim {}'
seq $S0 $(( S0 + 119 )) | xargs -P 40 -I{} bash -c 'arms {}'
echo done
