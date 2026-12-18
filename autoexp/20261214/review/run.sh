#!/bin/bash
# Simulated review supplementary experiments (challenges 2 and 3), tuning seeds 3002..3120 even (60 trees), arms SC7, A5, A7 (Rv fixed 4.72 = reference calibration).
# settings (all = hsdf base: ontbadf errors, drop bad reads, depth-disp 0.2, 36 kb, 40x, unless changed):
#   r2: --site-error-disp 2 | r12: 12 | r20: 20 | bad15: --bad-read-frac 0.15 (R 6) | L15: --read-length 15000 (R 6)
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/review; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b; X=$R/autoexp/20261214
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
args() { SD=6; BF=0.07; L=36000
  case $1 in r2) SD=2;; r12) SD=12;; r20) SD=20;; bad15) BF=0.15;; L15) L=15000;; esac
  echo "--n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $L --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac $BF --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp $SD --depth-disp 0.2"; }
sim() { S=$1; W=$D/$S/s$2; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_sd --n-clones $(kof $2) $(args $S) --seed $2 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
arm() { S=$1; W=$D/$S/s$2; a=$3
  case $a in sc7) [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1;;
    a5) [ -s $W/a5_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $X/a5/sc7cbsz_na.py $W 0.014 > $W/work/a5.log 2>&1;;
    a7c) [ -s $W/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7c.log 2>&1;; esac || echo $S s$2 $a FAIL; }
export -f kof args sim arm; export D B R Y X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SETS="${*:-r12 L15 bad15 r20 r2}"
for S in $SETS; do for s in $(seq 3002 2 3120); do echo $S $s; done; done | xargs -P 20 -n 2 bash -c 'sim $0 $1'
for S in $SETS; do for s in $(seq 3002 2 3120); do for a in a7c sc7 a5; do echo $S $s $a; done; done; done | xargs -P ${P:-14} -n 3 bash -c 'arm $0 $1 $2'
echo done
