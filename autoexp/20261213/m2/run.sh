#!/bin/bash
# M2: real-data filters transferred to simulation. Per filter F: artefacts = HG008 T/N FPs surviving F (count and read rates,
# m2/real_filters.txt), true SNVs dropped at random at F's TP removal rate; then haploclone hpp seeds 1 4 5.
# usage: bash run.sh F FRAC TP_RATE    (set dir tune/m2_F)
set -u
N=/bip8_disk/boyu114/autoexp_20261213_data; B=$N/bin; T=/bip8_disk/boyu114/main_work/tools; R=/bip8_disk/boyu114/main_work/autoexp/20261213
F=$1; FRAC=$2; TPR=$3; Z=m2_$F
sim() { k=$1; s=$2; p=$3; W=$N/tune/$Z/p$p/s$s; [ -s $W/in/pairs.tsv ] && return 0; mkdir -p $W
  for ds in $s 1$s 2$s; do $B/diplosim_af --n-clones $k --n-snv 1000 --coverage 40 --min-tumour-purity $p --max-tumour-purity $p --read-length 20000 --snvs-per-mb 5 --seed $ds --noise-profile ont --artifact-frac $FRAC --artifact-from $N/m2/fp_rates_$F.tsv --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/raw > $W/conv.log 2>&1 && python3 $R/m2/drop_tp.py $W/raw $W/in $TPR $s; }
hc() { W=$1; h=$2; I=$W/in; O=$W/hpp/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f sim hc; export N B T R Z FRAC TPR F OMP_NUM_THREADS=1
for p in 1.0 0.7; do for s in $(seq 1 60); do k=$(( (s-1)/20 + 3 )); echo $k $s $p; done; done | xargs -P 15 -n 3 bash -c 'sim "$@"' _
for p in 1.0 0.7; do for s in $(seq 1 60); do for h in 1 4 5; do echo $N/tune/$Z/p$p/s$s $h; done; done; done | xargs -P 15 -n 2 bash -c 'hc "$@"' _
echo done $F
