#!/bin/bash
# purity sweep, one read draw per tree; rules in README.md. usage: bash run.sh "<purities>" "<seeds, default both batches>"
export D=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1; export L=$(dirname $(readlink -f $0)); ulimit -v 8000000
OLD="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
P=${1:-"0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0"}; S=${2:-"$OLD $(cat $L/../2026-12-20_joint_fresh50/seeds.txt)"}
one(){ p=$1; s=$2; W=$D/sets/purity$p/s$s; T=$W/tree; mkdir -p $W/work $T; MB=5; [ $s = 31008 ] && [ $p != 1.0 ] && MB=5.001  # 31008: at exactly 5 per Mb the simulator draws two SNVs at one position when purity < 1
  [ -s $W/in/pairs.tsv ] || { $D/bin/diplosim_rs --n-clones 3 --n-snv 1000 --seed $s --read-seed $((95000+s)) --coverage 40 --min-tumour-purity $p --max-tumour-purity $p --read-length 20000 --snvs-per-mb $MB \
    --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1 || { echo "SIMFAIL $p $s"; return; }; }
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv
  for a in rust_rule rust_joint; do [ -s $T/$a.nwk ] && continue; X=; [ $a = rust_rule ] && X=--precluster-joint-rule; t=$(date +%s.%N)
    $D/bin/haploclone_joint_purity --pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv run -i $W/in/data_hp.tsv -o $T/run_$a --precluster-joint $X --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$a.log 2>&1 \
      && $D/bin/haploclone_joint_purity map -i $T/run_$a -o $T/$a.tsv -t $T/$a.nwk > $T/map_$a.log 2>&1 || echo "FAIL $p $s $a"; echo "$p $s $a $(echo "$(date +%s.%N)-$t" | bc)" >> $L/time.log; done; }
export -f one; date +%T; for p in $P; do for s in $S; do echo $p $s; done; done | xargs -P 20 -n 2 bash -c 'one "$@"' _; echo "DONE $(date +%T)"
