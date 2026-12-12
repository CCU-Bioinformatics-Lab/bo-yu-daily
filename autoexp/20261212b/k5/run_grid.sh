#!/bin/bash
# K5G: how much pair density / depth do 5-clone trees need? Same seeds 601-650 (same trees as k5, simulated directly), cfg dirs:
# c100d50 (100 kb, 50/Mb, 40x), c100d100 (100 kb, 100/Mb, 40x), c100d25x100 (100 kb, 25/Mb, 100x), c20d5x100 (20 kb, 5/Mb, 100x).
# Arms hpp, ps (M9), orp; seeds 1 4 5.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
sim() { c=$1; s=$2; W=$N/k5/$c/s$s; mkdir -p $W/ps; [ -s $W/in/pairs.tsv ] && return 0
  case $c in c100d50) RL=100000; D=50; COV=40;; c100d100) RL=100000; D=100; COV=40;; c100d25x100) RL=100000; D=25; COV=100;; c20d5x100) RL=20000; D=5; COV=100;; esac
  for ds in $s 1$s 2$s; do $B/diplosim_main --n-clones 5 --n-snv 1000 --coverage $COV --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $RL --snvs-per-mb $D --seed $ds --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1 &&
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv; }
hc() { W=$1; arm=$2; h=$3; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""
  [ $arm = orp ] && X="-c $W/oracle.tsv"; [ $arm = ps ] && X="-c $W/ps/clusters.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
ps() { W=$1; [ -s $W/ps/clusters.tsv ] || { timeout 3000 python3 $R/k5/pairsplit_k7.py $W/in/data_hp.tsv $W/in/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/ps/c.tmp > $W/ps/ps.log 2>&1 && mv $W/ps/c.tmp $W/ps/clusters.tsv; }; }
export -f sim hc ps; export N B R T OMP_NUM_THREADS=1
CS="c100d50 c100d100 c100d25x100 c20d5x100"
for c in $CS; do for s in $(seq 601 650); do echo $c $s; done; done | xargs -P 25 -n 2 bash -c 'sim "$@"' _
WS="$(for c in $CS; do for s in $(seq 601 650); do echo $N/k5/$c/s$s; done; done)"
for W in $WS; do echo $W hpp 1; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
for W in $WS; do echo $W; done | xargs -P 25 -I{} bash -c 'ps {}'
for W in $WS; do for h in 4 5; do echo $W hpp $h; done; for a in ps orp; do for h in 1 4 5; do echo $W $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
echo done
