#!/bin/bash
# the later sets of run2.sh, started early (same code, parameters, memory cap); skips finished ones
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 6000000
export M6_PAR="$(awk '{print $4,$6,$8,$10}' $R/autoexp/20261218/real11/cal.txt)"
m(){ [ -e $1/work/pruned.ok ] || { timeout 5000 python3 $R/autoexp/20261218/real11/m6c.py $1 > $1/work/m6c.log 2>&1 && touch $1/work/pruned.ok || echo "FAIL $1"; }; }; export -f m
for s in v_k4 v_disp6 v_out3x v_gap0.10 v_gap0.20 v_gap0.05 v_gap0.15 v_k5; do ls -d $X/sets/$s/s*/in; done | sed 's,/in$,,' | xargs -P 40 -I{} bash -c 'm {}'; echo DONE4
