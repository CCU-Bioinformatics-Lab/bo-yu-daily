#!/bin/bash
# M7 stacking: M4 clusters (pa/h1/clusters.tsv; computed for holdc20) -> restart soft tree search. Arms m7k (keep M4 labels), m7r (relabel).
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
one() { W=$1; arm=$2; O=$W/$arm; [ -s $O/x_map.nwk ] && return 0
  if [ ! -s $W/pa/h1/clusters.tsv ]; then mkdir -p $W/pa/h1; python3 $R/m4/pairassign.py $W/in/data_hp.tsv $W/in/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/pa/h1/clusters.tsv > $W/pa/h1/pa.log 2>&1; fi
  K=""; [ $arm = m7k ] && K="--keep-labels"
  python3 -W ignore $R/m7/ours_fixed.py $W/in $O --soft --pi-iters 5 --init-clusters $W/pa/h1/clusters.tsv $K > $W/$arm.log 2>&1; }
export -f one; export N R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TUNE="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
{ for s in $TUNE; do echo $N/g1/c100d25/s$s; echo $N/g1/c20d5/s$s; done
  for s in $(cat $R/hold/lin.txt $R/hold/br.txt); do echo $N/hold/c100d25/s$s; done
  for s in $(cat $R/hold/lin2.txt $R/hold/br2.txt); do echo $N/hold2/c100d25/s$s; echo $N/holdc20/s$s; done
  for s in $(cat $R/hold/lin.txt $R/hold/br.txt); do echo $N/holdc20/s$s; done; } |
while read W; do echo $W m7k; echo $W m7r; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
echo done
