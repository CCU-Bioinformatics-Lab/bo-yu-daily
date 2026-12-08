#!/bin/bash
# usage: run_cluster_batch.sh RUN_DIR SEEDS... ; needs RUN_DIR/clusters_s<seed>.tsv
D=$1; shift
HC=/bip8_disk/boyu114/haploclone/target/release/haploclone
IN=${IN:-/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work}
for s in "$@"; do for h in 1 2; do
  echo "$s $h"
done; done | xargs -P 24 -n 2 bash -c '
  s=$0; h=$1; r='"$D"'/run_s${s}_h${h}
  t0=$(date +%s.%N)
  '"$HC"' run -i '"$IN"'/in$s/data.tsv -c '"$D"'/clusters_s$s.tsv -o $r -d binomial -b 1000 -n 30000 --num-chains 8 --seed $h > $r.log 2>&1 &&
  '"$HC"' map -i $r -o ${r}_map.tsv -t ${r}_map.nwk >> $r.log 2>&1
  t1=$(date +%s.%N); echo -e "$s\t$h\t$(echo "$t1-$t0"|bc)" >> '"$D"'/times.tsv; echo done $s $h'
