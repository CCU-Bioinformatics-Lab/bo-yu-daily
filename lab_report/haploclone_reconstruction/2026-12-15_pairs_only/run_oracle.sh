#!/bin/bash
# Slide 10 at seed 1 (2026-12-15, user: unify slides 6-10 on haploclone seed 1). Same as autoexp/20261212b/m1/run_oracle.sh
# (true clusters via -c + read pairs, tree search only) but haploclone seed 1 only; originals were deleted.
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; I0=$D/pairs; B=$D/bin; O=$D/pairsonly_20261215/oracle_h1
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { s=$1; I=$I0/s$s/in; W=$O/s$s; mkdir -p $W; ln -sfn $I $W/in
  [ -s $W/orc_map.tsv ] && return
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $I/truth.tsv > $W/oracle.tsv
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  OMP_NUM_THREADS=1 $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $W/oracle.tsv -o $W/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $W/run -o $W/orc_map.tsv -t $W/orc_map.nwk > $W/map.log 2>&1; }
export -f one; export D I0 B O
for s in $SEEDS; do echo $s; done | xargs -P 50 -n 1 bash -c 'one "$@"' _
echo done
