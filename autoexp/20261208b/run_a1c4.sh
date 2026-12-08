#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_pairs
B=autoexp/20261208b
for x in "c5 201 220" "h5 401 440"; do set -- $x; for m in a1 a1c4; do for s in $(seq $2 $3); do echo "$1 $m $s"; done; done; done | xargs -P 20 -n 3 bash -c '
  set=$0; m=$1; s=$2; H=/bip8_disk/boyu114/autoexp_20261208b_data/pairs/$set; D='"$B"'/run_${m}_$set; mkdir -p $D
  X=""; [ $m = a1c4 ] && X="--pairs $H/in$s/pairs.tsv --segments $H/in$s/segments.tsv --hp-data $H/in$s/data_hp.tsv"
  '"$HC"' --hp-mode a1 $X run -i $H/in$s/data_hp.tsv -o $D/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $D/r_s$s.log 2>&1
  '"$HC"' --hp-mode a1 map -i $D/r_s$s -o $D/r_s${s}_map.tsv -t $D/r_s${s}_map.nwk >> $D/r_s$s.log 2>&1; echo done $set $m $s'
echo all done
