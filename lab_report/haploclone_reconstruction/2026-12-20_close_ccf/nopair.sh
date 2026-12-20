#!/bin/bash
# Joint model with the pair table dropped (HP counts only) for every close-CCF tree that does not have this control yet.
D=/bip8_disk/boyu114/autoexp_20261218_data/sets; J=$(dirname $(readlink -f $0))/../2026-12-19_joint_same_reads; export J OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 8000000
awk '$1=="TRUNK"||$1=="below"{print $3,$4}' features.txt | while read b s; do for q in 0 1 2 3 4; do [ $b = old ] && echo $D/q$q/s$s || echo $D/fresh$q/s$s; done; done |
 xargs -P 50 -I{} sh -c '[ -s {}/kpath_joint_nopair.tsv ] || NOPAIR=1 timeout 5000 python3 $J/joint_clean.py {} > {}/work/jointnp.log 2>&1 || echo FAIL {}'
