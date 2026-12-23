#!/bin/bash
# usage: bash run.sh   36 haploclone runs, at most 30 at a time; o = no loss evidence, l = with it
export D=/bip8_disk/boyu114/autoexp_runs/data/hg008_loss_run_20261222 B=/bip8_disk/boyu114/autoexp_runs/data/loss_evidence_20261222/bin/hp_l2 AX=/bip8_disk/boyu114/main_work/autoexp/20261221/arms OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ W=$1 A=$2; I=$W/in O=$W/$A; mkdir -p $O; ulimit -v 12000000; case $W in *ONT*) E=ont;; *) E=hifi;; esac; J="--precluster-joint --joint-errors $E --own-hp-counts --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-artefact"; [ $A = l ] && J="$J --joint-loss"; S=$(date +%s)
  { timeout 3000 $B --pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv run -i $I/data_hp.tsv -o $O/run $J -d binomial -b 5 -n 5 --num-chains 1 --seed 1 && python3 -I $AX/jt2map.py $O/run $O; } > $O/arm.log 2>&1 && R=ok || R=FAIL; echo "$R $W $A $(( $(date +%s) - S )) s"; }
export -f one; for a in o l; do for w in $D/*/d*/*; do echo $w $a; done; done | xargs -P 30 -n 2 bash -c 'one "$@"' _
