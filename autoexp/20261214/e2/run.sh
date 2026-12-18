#!/bin/bash
# E2: tuning seeds 3001-3120 under the HG008-measured ONT bad-read mixture (diplosim badreads-20261214 9dd931a).
# good reads alt->ref 0.014 / ref->alt 0.003; 7% bad reads 0.20 / 0.05; HP mis-tag 0.002. Mean alt->ref 0.027 (= ONT setting).
# settings: ontbad (all reads; SC7 E=0.029 eps=0.027), ontbadf (--drop-bad-reads = mean-BQ<20 filter; E=0.016 eps=0.014).
# E rule as SC7 (germline-measurable total alt->ref + 0.002). arms: sc7, hpp (base_h1/4/5). usage: bash run.sh <setting>
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/tune; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; Y=$R/autoexp/20261213b
S=$1; case $S in ontbad) XF=""; E=0.029; e=0.027;; ontbadf) XF="--drop-bad-reads"; E=0.016; e=0.014;; esac
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_bad --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 $XF \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
sc7() { W=$D/$S/s$1; [ -s $W/sc7_map.nwk ] || SC7_E=$E timeout 3600 python3 $Y/r3/sc7_na.py $W $e > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL; }
run() { W=$D/$S/s$1; h=$2; P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
export -f kof sim sc7 run; export D B R Y S XF E e OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 20 -I{} bash -c 'sim {}'
seq 3001 3120 | xargs -P 15 -I{} bash -c 'sc7 {}'
{ for s in $(seq 3001 3120); do for h in 1 4 5; do echo "$s $h"; done; done; } | xargs -P 6 -n 2 bash -c 'run $0 $1'
echo done
