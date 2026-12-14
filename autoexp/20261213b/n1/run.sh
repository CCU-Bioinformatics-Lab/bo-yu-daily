#!/bin/bash
# N1: tune2 seeds 3001-3120 (K 3/4/5 by 40) at L36 + HG008-calibrated T/N false SNVs (cal_tn); baseline hpp seeds 1/4/5 (as sets/run_set.sh run) + SC4 eps 0.
# usage: bash run.sh [seeds...]   output /bip8_disk/boyu114/autoexp_20261213b_data/n1/L36n/s<seed>/
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work; O=$D/n1/L36n
AF=/bip8_disk/boyu114/autoexp_20261213_data/bin/diplosim_af
SEEDS="${*:-$(seq 3001 3120)}"
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { s=$1; W=$O/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $AF --n-clones $(kof $s) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
     --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0.153 --artifact-from $R/autoexp/20261213/calib/fp_rates_clairs_tn.tsv \
     --seed $s --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1; }; }
run() { s=$1; h=$2; W=$O/s$s
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
export -f kof sim run; export D B R O AF OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in $SEEDS; do echo $s; done | xargs -P 25 -n 1 bash -c 'sim $0'
for h in 1 4 5; do for s in $SEEDS; do echo "$s $h"; done; done | xargs -P 25 -n 2 bash -c 'run $0 $1'
for s in $SEEDS; do [ -s $O/s$s/sc4_map.nwk ] || echo $O/s$s; done | xargs -P 25 -I{} python3 $R/autoexp/20261213b/n1/sc4_na.py {} 0 > /dev/null
echo done
