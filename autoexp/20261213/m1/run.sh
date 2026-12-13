#!/bin/bash
# M1: filters then haploclone hpp (seeds 1 4 5). usage: bash run.sh SET MODE...   (SET = tune/<noise>)
set -u
N=/bip8_disk/boyu114/autoexp_20261213_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261213
S=$1; shift; MODES="$*"
hc() { W=$1; m=$2; h=$3; I=$W/f_$m; O=$W/$m/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
fl() { W=$1; m=$2; [ -s $W/f_$m/filt.log ] || python3 $R/m1/filt.py $W/in $W/f_$m $m > $W/f_$m.err 2>&1; }
export -f hc fl; export N B R OMP_NUM_THREADS=1
WS=$(ls -d $N/$S/p*/s*)
for W in $WS; do for m in $MODES; do echo $W $m; done; done | xargs -P 25 -n 2 bash -c 'fl "$@"' _
for W in $WS; do for m in $MODES; do for h in 1 4 5; do echo $W $m $h; done; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
echo done
