#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_pairs
B=autoexp/20261208b
for x in "c3 1 20" "c5 201 220" "h5 401 440"; do set -- $x; H=/bip8_disk/boyu114/autoexp_20261208b_data/pairs/$1
  for m in $MODES; do D=$B/run_c4tree${TAG}_${m}_$1; mkdir -p $D
    for s in $(seq $2 $3); do X=""; [ $m = c4 ] && X="$POOL --pairs $H/in$s/pairs.tsv --segments $H/in$s/segments.tsv --hp-data $H/in$s/data_hp.tsv"
      $HC run -i $H/in$s/data.tsv -c $B/run_pairs_$1/clusters_s$s.tsv $X -o $D/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $D/r_s$s.log 2>&1
      $HC map -i $D/r_s$s -o $D/r_s${s}_map.tsv -t $D/r_s${s}_map.nwk >> $D/r_s$s.log 2>&1
    done; done; done
echo all done
