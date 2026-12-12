#!/bin/bash
# V1 (2026-12-12b): callable version (alt >= 2) of the 50 tuning trees; arms hpp (HP pre-clustering + pairs) and orc (true clusters + pairs), seeds 1-3.
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data/pairs; N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
prep() { s=$1; W=$N/v1/s$s; mkdir -p $W; python3 $R/v1/filter_callable.py $D/s$s/in $W/in 2 > $W/filter.log &&
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv; }
one() {
  s=$1; arm=$2; hs=$3; W=$N/v1/s$s; I=$W/in; O=$N/v1/$arm/h$hs/s$s; mkdir -p $O; ln -sfn $I $O/in
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""; [ $arm = orc ] && X="-c $W/oracle.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/hpp_map.tsv -t $O/hpp_map.nwk > $O/map.log 2>&1
}
export -f prep one; export D N B R OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 50 -I{} bash -c 'prep {}'
for s in $SEEDS; do for a in hpp orc; do for h in 1 2 3; do echo $s $a $h; done; done; done | xargs -P 50 -n 3 bash -c 'one "$@"' _
echo done
