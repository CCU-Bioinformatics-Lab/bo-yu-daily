#!/bin/bash
# L30 trees again without the fake SNVs: same binary (hp_l3), same options as arm l3_la of ../2026-12-22_loss_model_fix/run.sh
export S=/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222 O=/bip8_disk/boyu114/autoexp_runs/data/l30_nofake_20261222 HERE=$(dirname $(readlink -f $0)) AX=/bip8_disk/boyu114/main_work/autoexp/20261221/arms RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one(){ s=$1 I=$O/test/hg8r/L30/s$s/r0/in A=$O/test/hg8r/L30/s$s/r0/l3_la; [ -s $A/tree.nwk ] && return; mkdir -p $A; ulimit -v 8000000
  $HERE/target/release/nofake $S/test/hg8r/L30/s$s/r0/in $I
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1' $I/data_hp.tsv > $A/a1.tsv
  { timeout 3000 $S/bin/hp_l3 --pairs $I/pairs.tsv --hp-data $A/a1.tsv --segments $I/segments.tsv run -i $A/a1.tsv -o $A/run --precluster-joint --joint-errors ont --own-hp-counts --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-loss --joint-artefact -d binomial -b 5 -n 5 --num-chains 1 --seed 1 && python3 -I $AX/jt2map.py $A/run $A; } > $A/arm.log 2>&1 || echo "FAIL $s"; }
export -f one; tail -n +2 $HERE/../2026-12-22_loss_model_fix/test_chain.tsv | cut -f1 | xargs -P 26 -n 1 bash -c 'one "$@"' _; echo "DONE nofake $(date +%T)"
