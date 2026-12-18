#!/bin/bash
# E3: is SC7's over-splitting under full-read generation caused by VAF/pair consistency (same reads), not by error structure?
# Both settings: independent errors alt->ref 0.014, ref->alt 0.003, HP mis-tag 0.002 (noise-profile ont), 36 kb, 40x.
#  ontlo   = old generator (diplosim_err; counts and pairs drawn independently)
#  ontfull = full-read generator (diplosim_bad, --bad-read-frac 0.07 with bad rates = good rates -> no bad reads in effect; counts, pairs from same reads)
# SC7 E=0.016 eps=0.014. usage: bash run.sh <setting>
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/tune; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b
S=$1
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
COM="--n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003"
case $S in ontlo) BIN=$B/diplosim_err; XF="";; ontfull) BIN=$B/diplosim_bad; XF="--read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.014 --bad-read-ref-to-alt 0.003";; esac
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $BIN --n-clones $(kof $1) $COM $XF --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
sc7() { W=$D/$S/s$1; [ -s $W/sc7_map.nwk ] || SC7_E=0.016 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.014 > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL; }
export -f kof sim sc7; export D B R Y S COM BIN XF OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 20 -I{} bash -c 'sim {}'
seq 3001 3120 | xargs -P 15 -I{} bash -c 'sc7 {}'
echo done
