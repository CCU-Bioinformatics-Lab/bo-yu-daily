#!/bin/bash
# usage: bash run_l3.sh   the 18 HG008 inputs again with hp_l3 (../../haploclone_reconstruction/2026-12-22_loss_model_fix), loss evidence on -> <input>/l3
export D=/bip8_disk/boyu114/autoexp_runs/data/hg008_loss_run_20261222 B=/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222/bin/hp_l3 AX=/bip8_disk/boyu114/main_work/autoexp/20261221/arms OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ W=$1; I=$W/in O=$W/l3; mkdir -p $O; ulimit -v 12000000; case $W in *ONT*) E=ont;; *) E=hifi;; esac; S=$(date +%s)
  { timeout 3000 $B --pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv run -i $I/data_hp.tsv -o $O/run --precluster-joint --joint-errors $E --own-hp-counts --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-artefact --joint-loss -d binomial -b 5 -n 5 --num-chains 1 --seed 1 && python3 -I $AX/jt2map.py $O/run $O; } > $O/arm.log 2>&1 && R=ok || R=FAIL; echo "$R $W $(( $(date +%s) - S )) s"; }
export -f one; for w in $D/*/d*/*; do echo $w; done | xargs -P 18 -n 1 bash -c 'one "$@"' _; echo DONE
