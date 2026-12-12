#!/bin/bash
# Feature check 2: read pairs (2026-12-12). Same 50 balanced trees as check 1 (25 linear + 25 branching seeds), same fixed params,
# plus diplosim --read-length 20000 --snvs-per-mb 5 (SNV counts identical to check 1; only pairs.tsv added).
# Arm hpp = haploclone HP pre-clustering + C4 read-pair term (--pairs, pair-pool default). Compared with check 1's hp arm.
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; W=$D/pairs/s$s; mkdir -p $W
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --seed $s --out $W/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null; }
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/hpp_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/run_hpp -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_hpp.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/run_hpp -o $W/hpp_map.tsv -t $W/hpp_map.nwk > $W/map_hpp.log 2>&1; }
}
export -f one; export D B R OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'one {}'
echo done
