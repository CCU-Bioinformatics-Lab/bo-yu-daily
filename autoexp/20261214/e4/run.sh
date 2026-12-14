#!/bin/bash
# E4: depth reference: ontbadf at 80x (setting ontbadf80). arms sc7 (+hpp) here; a5 via e4/arms.sh.
# good reads alt->ref 0.014 / ref->alt 0.003; 7% bad reads 0.20 / 0.05; HP mis-tag 0.002. Mean alt->ref 0.027 (= ONT setting).
# settings: ontbad (all reads; SC7 E=0.029 eps=0.027), ontbadf (--drop-bad-reads = mean-BQ<20 filter; E=0.016 eps=0.014).
# E rule as SC7 (germline-measurable total alt->ref + 0.002). arms: sc7, hpp (base_h1/4/5). usage: bash run.sh <setting>
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/tune; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b
S=$1; XF="--drop-bad-reads"; E=0.016; e=0.014
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_bad --n-clones $(kof $1) --n-snv 1000 --coverage 80 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 $XF \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
sc7() { W=$D/$S/s$1; [ -s $W/sc7_map.nwk ] || SC7_E=$E timeout 3600 python3 $Y/r3/sc7_na.py $W $e > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL; }
export -f kof sim sc7; export D B R Y S XF E e OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 20 -I{} bash -c 'sim {}'
seq 3001 3120 | xargs -P 6 -I{} bash -c 'sc7 {}'
echo done
