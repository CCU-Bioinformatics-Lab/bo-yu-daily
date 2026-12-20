#!/bin/bash
# Both batches, 5 runs: joint clustering with the hard rule, then the unchanged tree step (same options and seed as before). usage: bash run.sh
export B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main H=$(dirname $(readlink -f $0)) D=/bip8_disk/boyu114/autoexp_20261218_data/sets
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1; ulimit -v 8000000
one(){ W=$1; T=$W/tree; I0=$W/work/a1.tsv; pf=$T/pairs.tsv; [ -s $pf ] || pf=$T/pairs.joint.tsv
  [ -s $W/rule_c.tsv ] || timeout 14000 python3 $H/joint_rule.py $W > $W/work/rule.log 2>&1 || { echo "RULEFAIL $W"; return; }
  for x in "vaf 100" "hp 1"; do set -- $x; a=rule_$1$2; [ -s $T/$a.nwk ] && continue; case $1 in vaf) I=$I0;; hp) I=$T/in_hp.tsv;; esac
    P="--pairs $pf --hp-data $I0 --segments $W/in/segments.tsv --pair-weight $2"
    $B --hp-mode base $P run -i $I -c $W/rule_c.tsv -o $T/run_$a -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$a.log 2>&1 && $B --hp-mode base $P map -i $T/run_$a -o $T/$a.tsv -t $T/$a.nwk > $T/map_$a.log 2>&1 || echo "FAIL $W $a"; done; }
export -f one; date +%T; ls -d $D/q[0-4]/s* $D/fresh[0-4]/s* | while read W; do [ -s $W/joint_c.tsv ] && echo $W; done | xargs -P 60 -I{} bash -c 'one {}'
ls $D/*/s*/tree/rule_hp1.nwk | wc -l; date +%T
