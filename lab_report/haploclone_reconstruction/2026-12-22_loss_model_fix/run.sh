#!/bin/bash
# usage: bash run.sh <set> <cond:draws:arm,arm> ...   all jobs mixed in random order, NP (30) at a time; arm = <binary>_<options> as in ../2026-12-22_loss_evidence/run.sh
export HERE=$(dirname $(readlink -f $0)) D=/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222 AX=/bip8_disk/boyu114/main_work/autoexp/20261221/arms OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ A=$1 W=$2 L=$3; I=$W/in O=$W/$A; [ -s $O/tree.nwk ] && return; mkdir -p $O; ulimit -v 8000000; X=$D/bin/hp_${A%%_*} F=${A#*_}; E=ont; [ $L = clean ] && E=clean
  J="--precluster-joint --joint-errors $E --own-hp-counts"; CN=0; head -1 $I/data_hp.tsv | grep -q cnm_hp1 && CN=1
  [ $CN = 1 ] && J="$J --joint-cn --joint-cn-sub-m1 --joint-cn-mean"; [[ $F == *l* && $CN = 1 ]] && J="$J --joint-loss"; [[ $F == *a* ]] && J="$J --joint-artefact"; [[ $F == *b* ]] && J="$J --joint-bad-site-est"
  awk -F'\t' -v drop=$([[ $F == *n* ]] && echo 1 || echo 0) 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i;if($i=="cnm_hp1")p=i;if($i=="cnm_hp2")q=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a; m=($h=="HP1"&&p)?$p:($h=="HP2"&&q)?$q:1} v>=1 && !(drop && m<0.95)' $I/data_hp.tsv > $O/a1.tsv
  { timeout 3000 $X --pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv run -i $O/a1.tsv -o $O/run $J -d binomial -b 5 -n 5 --num-chains 1 --seed 1 && python3 -I $AX/jt2map.py $O/run $O; } > $O/arm.log 2>&1 || echo "FAIL $A $W"; }
export -f one; S=$1; shift; for q in "$@"; do IFS=: read c n a <<< $q; case $c in T*|C*) k=near;; *) k=chain;; esac
  for s in $(tail -n +2 $HERE/${S}_$k.tsv | cut -f1); do for r in $(seq 0 $((n - 1))); do for x in ${a//,/ }; do echo $x $D/$S/hg8r/$c/s$s/r$r hg8r; done; done; done; done | shuf --random-source=<(yes) | xargs -P ${NP:-30} -n 3 bash -c 'one "$@"' _; echo "DONE $S $(date +%T)"
