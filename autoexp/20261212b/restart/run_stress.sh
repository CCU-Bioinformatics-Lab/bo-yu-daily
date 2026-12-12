#!/bin/bash
# R1 stress (PROTOCOL addenda): realistic-density holdout (150 seeds) with (e) --pair-read-error 0.01 re-simulated, and (c) callable
# (alt >= 2) filter of holdc20. Arms: hpp (seeds 1 4 5) and ours.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
OURS="python3 -W ignore $R/restart/ours.py"
sim() { s=$1; W=$N/holdc20e/s$s; mkdir -p $W; [ -s $W/in/pairs.tsv ] && return 0
  $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --pair-read-error 0.01 --seed $s --out $W/sim > $W/sim.log 2>&1 &&
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; }
filt() { s=$1; W=$N/holdc20c/s$s; [ -s $W/in/pairs.tsv ] && return 0; mkdir -p $W; python3 $R/v1/filter_callable.py $N/holdc20/s$s/in $W/in 2 > $W/filter.log; }
hpp() { W=$1; h=$2; I=$W/in; O=$W/hpp/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
ours() { W=$1; O=$W/ours; [ -s $O/x_map.nwk ] && return 0; $OURS $W/in $O --soft --ksel joint --pi-iters 5 > $W/ours.log 2>&1; }
export -f sim filt hpp ours; export N B R T OURS OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
HS="$(cat $R/hold/lin.txt $R/hold/br.txt $R/hold/lin2.txt $R/hold/br2.txt)"
echo $HS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'sim {}; filt {}'
{ for s in $HS; do echo $N/holdc20e/s$s; echo $N/holdc20c/s$s; done; } | xargs -P 25 -I{} bash -c 'ours {}'
{ for s in $HS; do for h in 1 4 5; do echo $N/holdc20e/s$s $h; echo $N/holdc20c/s$s $h; done; done; } | xargs -P 25 -n 2 bash -c 'hpp "$@"' _
echo done
