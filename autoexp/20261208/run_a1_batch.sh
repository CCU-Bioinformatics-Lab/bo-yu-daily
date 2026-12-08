#!/bin/bash
# usage: run_a1_batch.sh IN_DIR OUT_DIR HC_SEED SEEDS...   (A1, same settings as the 11-20 baseline)
IN=$1; D=$2; H=$3; shift 3; mkdir -p $D
HC=/bip8_disk/boyu114/haploclone/target/release/haploclone
for s in "$@"; do echo $s; done | xargs -P 20 -I{} bash -c '
  r='"$D"'/run_s{}_a1_h'"$H"'; t0=$(date +%s)
  '"$HC"' --hp-mode a1 run -i '"$IN"'/in{}/data_hp.tsv -o $r -d binomial -b 1000 -n 3000 --num-chains 4 --seed '"$H"' > $r.log 2>&1 &&
  '"$HC"' --hp-mode a1 map -i $r -o ${r}_map.tsv -t ${r}_map.nwk >> $r.log 2>&1
  echo -e "{}\t$(( $(date +%s) - t0 ))" >> '"$D"'/times.tsv; echo done {}'
