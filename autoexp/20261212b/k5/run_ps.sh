#!/bin/bash
# M9: M5 pairsplit (M4 + pair-based splitting, KMAX 5->7, MINSIZE 5) on 5-clone trees, then haploclone -c + pairs, seeds 1 4 5.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
sed 's/^KMAX = 5$/KMAX = 7/' $R/m5/pairsplit.py > $R/k5/pairsplit_k7.py
one() { W=$1; h=$2; I=$W/in; O=$W/ps/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  until [ -s $W/ps/clusters.tsv ]; do sleep 5; done
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $W/ps/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
ps() { W=$1; mkdir -p $W/ps; [ -s $W/ps/clusters.tsv ] || { python3 $R/k5/pairsplit_k7.py $W/in/data_hp.tsv $W/in/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/ps/c.tmp > $W/ps/ps.log 2>&1 && mv $W/ps/c.tmp $W/ps/clusters.tsv; }; }
export -f one ps; export N B R OMP_NUM_THREADS=1
WS="$(for c in c100d25 c20d5; do for s in $(seq 601 650); do echo $N/k5/$c/s$s; done; done)"
for W in $WS; do echo $W; done | xargs -P 25 -I{} bash -c 'ps {}'
for W in $WS; do for h in 1 4 5; do echo $W $h; done; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
echo done
