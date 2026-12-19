#!/bin/bash
# Why does the read-pair tree step merge a clone close to the trunk (trees 1 20 29)? (user 2026-12-19: 三種比較.) Same data q0-q4 and same clustering files as tree.sh;
# only the tree step changes: CCF input (vaf = total counts, hp = own-HP counts, in_hp.tsv of tree_hp.sh) x read-pair weight (100 or 1). vaf100 = tree.sh itself.
# Fixed before running: main comparison = joint clustering, whole-tree topology, each arm against vaf100; lastweek clustering is extra.
export D=/bip8_disk/boyu114/autoexp_20261218_data/sets B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1; ulimit -v 8000000
one(){ W=$1; c=$2; e=$3; w=$4; T=$W/tree; a=${c}_$e$w; [ -s $T/$a.nwk ] && return
  case $c in lastweek) C=$W/work/run_hpr1.precluster.tsv;; joint) C=$W/joint_c.tsv;; esac; case $e in vaf) I=$W/work/a1.tsv;; hp) I=$T/in_hp.tsv;; esac
  P="--pairs $T/pairs.$c.tsv --hp-data $W/work/a1.tsv --segments $W/in/segments.tsv --pair-weight $w"
  $B --hp-mode base $P run -i $I -c $C -o $T/run_$a -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$a.log 2>&1 && $B --hp-mode base $P map -i $T/run_$a -o $T/$a.tsv -t $T/$a.nwk > $T/map_$a.log 2>&1 || echo "FAIL $W $a"; }
export -f one; date +%T; for c in joint lastweek; do for x in "hp 100" "vaf 1" "hp 1"; do for W in $D/q[0-4]/s*; do echo $W $c $x; done; done; done | xargs -P 45 -n 4 bash -c 'one "$@"' _; date +%T; ls $D/q*/s*/tree/*_*[01].nwk | wc -l
