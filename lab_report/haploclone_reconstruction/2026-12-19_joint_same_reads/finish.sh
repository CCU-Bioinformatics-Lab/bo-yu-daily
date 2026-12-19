#!/bin/bash
# Wait for the 250 joint runs, stop the remaining no-pair control runs of run.sh, then run that control on the nine trees only.
H=/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads; D=/bip8_disk/boyu114/autoexp_20261218_data/sets
export H OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 8000000
until [ $(ls $D/q[0-4]/s*/kpath_joint.tsv | wc -l) -ge 250 ]; do sleep 5; done
pkill -TERM -s 3333562   # session of my own run.sh, checked before writing this
sleep 2; echo "JOINT250 $(date +%T)"; cd $H; python3 score.py > summary.txt
for q in 0 1 2 3 4; do for s in 24 28 4 42 10 39 25 34 60; do echo $D/q$q/s$s; done; done | xargs -P 45 -I{} sh -c '[ -s {}/kpath_joint_nopair.tsv ] || NOPAIR=1 timeout 3000 python3 $H/joint_clean.py {} > {}/work/jointnp.log 2>&1 || echo FAIL {}'
python3 score.py | tee summary.txt; date +%T
