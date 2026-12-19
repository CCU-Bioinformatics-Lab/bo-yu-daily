#!/bin/bash
# Slide pairs-result, left bar (user 2026-12-19): HP clustering + HP ordering on q0-q4, so both bars use the same data and score as tree.sh.
# Same clustering file as arm lastweek; tree step = arm fhp of 2026-12-15_pairs_only/run_fixed.sh: own-HP counts (hp_counts.py), no read pairs, same options and seed.
export D=/bip8_disk/boyu114/autoexp_20261218_data/sets B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main H=$(dirname $(readlink -f $0))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1; ulimit -v 8000000
one(){ W=$1; T=$W/tree; [ -s $T/hponly.nwk ] && return
  python3 -I $H/../2026-12-15_pairs_only/hp_counts.py $W/work/a1.tsv $T/in_hp.tsv > $T/hp_counts.log 2>&1 &&
  $B --hp-mode base run -i $T/in_hp.tsv -c $W/work/run_hpr1.precluster.tsv -o $T/run_hponly -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_hponly.log 2>&1 &&
  $B --hp-mode base map -i $T/run_hponly -o $T/hponly.tsv -t $T/hponly.nwk > $T/map_hponly.log 2>&1 || echo "FAIL $W"; }
export -f one; date +%T; ls -d $D/q[0-4]/s* | xargs -P 45 -I{} bash -c 'one {}'; date +%T; ls $D/q[0-4]/s*/tree/hponly.nwk | wc -l
