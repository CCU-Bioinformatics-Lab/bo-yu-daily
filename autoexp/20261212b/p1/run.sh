#!/bin/bash
# P1 probe: does haploclone's pair-pool default cause the linear bias? Arms with --no-pair-pool: orpn (true clusters) and hppn (default
# pre-clustering), c20d5 tuning, seeds 1 4 5.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin
one() { s=$1; arm=$2; h=$3; W=$N/g1/c20d5/s$s; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --no-pair-pool"; X=""; [ $arm = orpn ] && X="-c $W/oracle.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f one; export N B OMP_NUM_THREADS=1
for s in 1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77; do for a in orpn hppn; do for h in 1 4 5; do echo $s $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
echo done
