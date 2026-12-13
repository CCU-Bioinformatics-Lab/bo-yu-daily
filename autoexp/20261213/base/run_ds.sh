#!/bin/bash
# Baseline noise (PROTOCOL): tuning set K=3/4/5 x 20 (seed 1-60), purity 1.0 / 0.7; haploclone hpp seeds 1 4 5.
# usage: bash run.sh SET_NAME NOISE_ARGS...   (SET_NAME e.g. clean, ont)
set -u
N=/bip8_disk/boyu114/autoexp_20261213_data; B=$N/bin; DS=${DS:-$B/diplosim_main}; export DS; T=/bip8_disk/boyu114/main_work/tools
Z=$1; shift; export NZ="$*"
sim() { k=$1; s=$2; p=$3; W=$N/tune/$Z/p$p/s$s; [ -s $W/in/pairs.tsv ] && return 0; mkdir -p $W
  for ds in $s 1$s 2$s; do $DS --n-clones $k --n-snv 1000 --coverage 40 --min-tumour-purity $p --max-tumour-purity $p --read-length 20000 --snvs-per-mb 5 --seed $ds $NZ --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; }
hc() { W=$1; arm=$2; h=$3; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f sim hc; export N B T Z OMP_NUM_THREADS=1
for p in 1.0 0.7; do for s in $(seq 1 60); do k=$(( (s-1)/20 + 3 )); echo $k $s $p; done; done | xargs -P 40 -n 3 bash -c 'sim "$@"' _
for p in 1.0 0.7; do for s in $(seq 1 60); do for h in 1 4 5; do echo $N/tune/$Z/p$p/s$s hpp $h; done; done; done | xargs -P 40 -n 3 bash -c 'hc "$@"' _
echo done
