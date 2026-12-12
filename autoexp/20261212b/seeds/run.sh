#!/bin/bash
# How common are stuck haploclone runs? 10 tuning trees (c100d25 inputs) x seeds 3 and 6-15, arm hpp; compare max log_p to seed 1.
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin
one() { s=$1; h=$2; I=$N/g1/c100d25/s$s/in; O=$N/seeds/s$s/h$h; mkdir -p $O
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1; }
export -f one; export N B OMP_NUM_THREADS=1
for s in 1 3 13 4 5 6 7 8 9 10; do for h in 3 6 7 8 9 10 11 12 13 14 15; do echo $s $h; done; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
echo done
