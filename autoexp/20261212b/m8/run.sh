#!/bin/bash
# M8: ours' clusters (its K choice, joint with tree + pairs) as the start of M4's pair-aware reassignment, then haploclone -c + pairs,
# seeds 1 4 5. Dense setting: tuning c100d25, hold1, hold2 (arm m8).
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
one() { W=$1; h=$2; I=$W/in; O=$W/m8/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  [ -s $W/m8/clusters.tsv ] || python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/ours/clusters.tsv $W/m8/clusters.tsv > $W/m8/pa.log 2>&1
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $W/m8/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f one; export N B R OMP_NUM_THREADS=1
TUNE="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
WS="$(for s in $TUNE; do echo $N/g1/c100d25/s$s; done; for s in $(cat $R/hold/lin.txt $R/hold/br.txt); do echo $N/hold/c100d25/s$s; done; for s in $(cat $R/hold/lin2.txt $R/hold/br2.txt); do echo $N/hold2/c100d25/s$s; done)"
for W in $WS; do echo $W 1; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
for W in $WS; do for h in 4 5; do echo $W $h; done; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
echo done
