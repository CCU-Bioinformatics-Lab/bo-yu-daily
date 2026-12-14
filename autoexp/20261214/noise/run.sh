#!/bin/bash
# Read-redraw noise run: tuning seeds 3001-3120 (K 3/4/5), read seeds 1 and 2 (diplosim readseed-20261214 06d05a7,
# bin/diplosim_rs); same args as x3/run.sh (ontsdf). Arms: sc7 and a7g (as a7/run2.sh). At most 10 processes.
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/noise; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b; X=$R/autoexp/20261214
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
one() { r=$1; s=$2; W=$D/rs$r/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_rs --n-clones $(kof $s) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2 \
    --seed $s --read-seed $r --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo rs$r s$s simFAIL; }
  [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1 || echo rs$r s$s sc7FAIL
  [ -s $W/a7g_map.nwk ] || A7_RV=6 A7_ARM=a7g SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7g.log 2>&1 || echo rs$r s$s a7gFAIL; }
export -f kof one; export D B R Y X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for r in 1 2; do for s in $(seq 3001 3120); do echo $r $s; done; done | xargs -P 10 -n 2 bash -c 'one $0 $1'
echo done
