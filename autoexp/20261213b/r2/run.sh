#!/bin/bash
# R2: on the R1 data (50 tuning seeds, 5.3 SNV/Mb, read length 20/36/111 kb), haploclone main 4f85f67 with the existing default-off
# pair pre-clustering flags: m4 = --precluster-pairs, m9 = --precluster-pairs-split; seeds 1/4/5. Output $D/r1/L<kb>/s<s>/<arm>_h<h>_map.*
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
run() { a=$1; L=$2; s=$3; h=$4; W=$D/r1/L$L/s$s
  case $a in m4) F=--precluster-pairs;; m9) F=--precluster-pairs-split;; esac
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/${a}_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run $F -i $W/in/data_hp.tsv -o $W/work/${a}$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/${a}$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/${a}$h -o $W/${a}_h${h}_map.tsv -t $W/${a}_h${h}_map.nwk >> $W/work/${a}$h.log 2>&1; }; }
export -f run; export D B OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for a in m4 m9; do for L in 20 36 111; do for h in 1 4 5; do for s in $SEEDS; do echo "$a $L $s $h"; done; done; done; done | xargs -P 25 -n 4 bash -c 'run $0 $1 $2 $3'
echo done
