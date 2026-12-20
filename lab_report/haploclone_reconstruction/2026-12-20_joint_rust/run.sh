#!/bin/bash
# Rust port (haploclone branch joint-precluster-20261220), one command from clustering to tree, both batches, rule on (rust_rule) and off (rust_joint). usage: bash run.sh
export D=/bip8_disk/boyu114/autoexp_20261218_data B=/bip8_disk/boyu114/autoexp_20261218_data/bin/haploclone_joint; ulimit -v 8000000
one(){ W=$1; a=$2; T=$W/tree; [ -s $T/$a.nwk ] && return; X=; [ $a = rust_rule ] && X=--precluster-joint-rule
  H="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"; s=$(date +%s.%N)
  $B $H run -i $W/in/data_hp.tsv -o $T/run_$a --precluster-joint $X --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$a.log 2>&1 && $B map -i $T/run_$a -o $T/$a.tsv -t $T/$a.nwk > $T/map_$a.log 2>&1 || echo "FAIL $W $a"; echo "$W $a $(echo "$(date +%s.%N)-$s" | bc)" >> $L/time.log; }
export -f one; export L=$(dirname $(readlink -f $0)); date +%T; for a in rust_rule rust_joint; do ls -d $D/sets/q[0-4]/s* $D/sets/fresh[0-4]/s* | while read W; do [ -s $W/joint_c.tsv ] && echo $W $a; done; done | xargs -P 18 -n 2 bash -c 'one "$@"' _; ls $D/sets/*/s*/tree/rust_*.nwk | wc -l; date +%T
