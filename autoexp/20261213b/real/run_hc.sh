#!/bin/bash
# usage: bash run_hc.sh <W> <seed>   haploclone main, base + pairs (as autoexp base/run.sh), on W/in
set -eu; W=$1; h=$2; B=/bip8_disk/boyu114/autoexp_20261213b_data/bin
P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
mkdir -p $W/work
$B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/hpp_h$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/hpp_h$h.log 2>&1
$B/haploclone_main --hp-mode base $P map -i $W/work/hpp_h$h -o $W/hpp_h${h}_map.tsv -t $W/hpp_h${h}_map.nwk >> $W/work/hpp_h$h.log 2>&1
