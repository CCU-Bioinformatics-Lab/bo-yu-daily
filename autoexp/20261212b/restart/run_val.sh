#!/bin/bash
# R1 validation of the from-scratch method (restart/ours.py, v6b: --soft --ksel joint --pi-iters 5).
# 1) holdout trees (hold/lin,br + lin2,br2 seeds) simulated directly at c20d5 settings -> hpp seeds 1 4 5 + ours
# 2) ours on existing inputs: tuning c100d25, hold/hold2 c100d25, callable c100d25c and v1 (c20d5 callable)
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
OURS="python3 -W ignore $R/restart/ours.py"
sim() { s=$1; W=$N/holdc20/s$s; mkdir -p $W; [ -s $W/in/pairs.tsv ] && return 0
  $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --seed $s --out $W/sim > $W/sim.log 2>&1 &&
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; }
hpp() { W=$1; h=$2; I=$W/in; O=$W/hpp/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
ours() { W=$1; O=$W/ours; [ -s $O/x_map.nwk ] && return 0; $OURS $W/in $O --soft --ksel joint --pi-iters 5 > $W/ours.log 2>&1; }
export -f sim hpp ours; export N B R T OURS OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
HS="$(cat $R/hold/lin.txt $R/hold/br.txt $R/hold/lin2.txt $R/hold/br2.txt)"
echo $HS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'sim {}'
{ for s in $HS; do echo $N/holdc20/s$s; done
  for s in 1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77; do echo $N/g1/c100d25/s$s; echo $N/g1/c100d25c/s$s; echo $N/g1/c20d5/s$s; done
  for s in $(cat $R/hold/lin.txt $R/hold/br.txt); do echo $N/hold/c100d25/s$s; done
  for s in $(cat $R/hold/lin2.txt $R/hold/br2.txt); do echo $N/hold2/c100d25/s$s; done; } | xargs -P 25 -I{} bash -c 'ours {}'
for s in $HS; do for h in 1 4 5; do echo $N/holdc20/s$s $h; done; done | xargs -P 25 -n 2 bash -c 'hpp "$@"' _
echo done
