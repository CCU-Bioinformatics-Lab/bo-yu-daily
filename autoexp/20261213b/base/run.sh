#!/bin/bash
# Baseline noise (opening): haploclone main 4f85f67 (8 chains), HP pre-clustering + pairs, seeds 1/4/5, on the 50 tuning trees
# (inputs = feature check 2, read-only). Output: $D/tune/s<s>/base_h<seed>_map.{tsv,nwk}. usage: bash run.sh
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; I=/bip8_disk/boyu114/feature_eval_20261212_data/pairs
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; h=$2; W=$D/tune/s$s; mkdir -p $W/work; [ -e $W/in ] || ln -s $I/s$s/in $W/in
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/base_h$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/base_h$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/base_h$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/base_h$h.log 2>&1 && rm -rf $W/work/base_h$h; }
}
export -f one; export D B I OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for h in 1 4 5; do for s in $SEEDS; do echo "$s $h"; done; done | xargs -P 25 -n 2 bash -c 'one $0 $1'
echo done
