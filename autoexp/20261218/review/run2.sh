#!/bin/bash
# same sets after prune.py; most important first; 6 GB memory cap per process
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 6000000
export M6_PAR="$(awk '{print $4,$6,$8,$10}' $R/autoexp/20261218/real11/cal.txt)"
m(){ [ -e $1/work/pruned.ok ] || { timeout 6000 python3 $R/autoexp/20261218/real11/m6c.py $1 > $1/work/m6c.log 2>&1 && touch $1/work/pruned.ok || echo "FAIL $1"; }; }; export -f m
for s in v_realclean v_realraw v_art2 v_z v_cis06 v_art5 v_cis20 v_out2x v_rate30 v_out3x v_disp6 v_k4 v_gap0.05 v_gap0.10 v_gap0.15 v_gap0.20 v_k5; do ls -d $X/sets/$s/s*/in; done | sed 's,/in$,,' | xargs -P 85 -I{} bash -c 'm {}'; echo REVIEWDONE
