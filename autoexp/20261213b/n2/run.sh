#!/bin/bash
# N2: haploclone baseline (seeds 1/4/5, as sets/run_set.sh run) + SC4 eps 0 (n1/sc4_na.py) on filtered inputs from make_inputs.py.
# usage: bash run.sh [versions...]  (default oracle t78 t60); output /bip8_disk/boyu114/autoexp_20261213b_data/n2/<version>/s<seed>/
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
VS="${*:-oracle t78 t60}"
[ -s $D/n2/filter_counts.tsv ] || python3 $R/autoexp/20261213b/n2/make_inputs.py
run() { W=$D/n2/$1/s$2; h=$3
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
sc4() { W=$D/n2/$1/s$2; [ -s $W/sc4_map.nwk ] || python3 $R/autoexp/20261213b/n1/sc4_na.py $W 0 > $W/work/sc4.log 2>&1; }
export -f run sc4; export D B R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{ for v in $VS; do for s in $(seq 3001 3120); do for h in 1 4 5; do echo "run $v $s $h"; done; echo "sc4 $v $s x"; done; done; } | xargs -P 25 -n 4 bash -c '$0 $1 $2 $3'
echo done
