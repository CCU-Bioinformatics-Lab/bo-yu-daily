#!/bin/bash
# MIXK (pre-registered in PROTOCOL addendum): fresh dense holdout with mixed clone counts: 3, 4, 5 clones x 40 seeds (801-840, 841-880,
# 881-920), 1+1, 1000 SNVs, purity 1, 40x, 100 kb, 25 SNVs/Mb. Arms: hpp, pa (M4), ps (M9 split, K<=7), seeds 1 4 5; ours afterwards.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
sim() { k=$1; s=$2; W=$N/mixk/s$s; mkdir -p $W/pa $W/ps; [ -s $W/in/pairs.tsv ] && return 0
  for ds in $s 1$s 2$s; do $B/diplosim_main --n-clones $k --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 100000 --snvs-per-mb 25 --seed $ds --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; }
hc() { W=$1; arm=$2; h=$3; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""
  [ $arm != hpp ] && X="-c $W/$arm/clusters.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
cl() { W=$1; I=$W/in
  [ -s $W/pa/clusters.tsv ] || { python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/pa/c.tmp > $W/pa/pa.log 2>&1 && mv $W/pa/c.tmp $W/pa/clusters.tsv; }
  [ -s $W/ps/clusters.tsv ] || { python3 $R/k5/pairsplit_k7.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/ps/c.tmp > $W/ps/ps.log 2>&1 && mv $W/ps/c.tmp $W/ps/clusters.tsv; }; }
export -f sim hc cl; export N B R T OMP_NUM_THREADS=1
{ for s in $(seq 801 840); do echo 3 $s; done; for s in $(seq 841 880); do echo 4 $s; done; for s in $(seq 881 920); do echo 5 $s; done; } | xargs -P 25 -n 2 bash -c 'sim "$@"' _
WS="$(for s in $(seq 801 920); do echo $N/mixk/s$s; done)"
for W in $WS; do echo $W hpp 1; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
for W in $WS; do echo $W; done | xargs -P 25 -I{} bash -c 'cl {}'
for W in $WS; do for h in 4 5; do echo $W hpp $h; done; for a in pa ps; do for h in 1 4 5; do echo $W $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
echo done
