#!/bin/bash
# C3 probe (outer 1): HG008-like trunk-heavy trees (--prop-truncal-snvs 0.85; HG008 bulk: ~7,800 truncal vs a few hundred
# visible subclonal), otherwise base/run.sh noise. 30 trees seeds 6001-6030 (K3 6001-6010, K4 6011-6020, K5 6021-6030).
# Arms: a7c (A7) and a7c on the same trees with --prop-truncal-snvs 0.5 (default) for a paired contrast.
# usage: bash run.sh <prop_truncal> [parallel]
set -u
PT=$1; P=${2:-12}; S=c3_pt${PT}; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261214
kof() { o=$(( $1 - 6001 )); if [ $o -lt 10 ]; then echo 3; elif [ $o -lt 20 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_rs --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2 \
    --prop-truncal-snvs $PT --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
arm() { W=$D/$S/s$1; [ -s $W/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 2700 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7c.log 2>&1 || echo $W a7cFAIL; }
export -f kof sim arm; export PT S D B R X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 6001 6030 | xargs -P 16 -I{} bash -c 'sim {}'
seq 6001 6030 | xargs -P $P -I{} bash -c 'arm {}'
echo done
