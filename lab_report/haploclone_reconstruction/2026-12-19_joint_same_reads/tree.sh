#!/bin/bash
# Full trees (user 2026-12-19: judge by the whole tree topology, not clusters only). Same data q0-q4; the ONLY difference is the clustering file:
#   A lastweek = haploclone HP clustering (work/run_hpr1.precluster.tsv)   B joint = HP + read-pair joint clustering (joint_c.tsv, labels.py)
# Tree step identical: haploclone, read pairs decide (--pair-weight 100), options and seed of 2026-12-15_pairs_only/run_fixed.sh (arm fpair).
export D=/bip8_disk/boyu114/autoexp_20261218_data/sets B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main H=$(dirname $(readlink -f $0))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1; ulimit -v 8000000
ls -d $D/q[0-4]/s* | xargs -P 45 -I{} sh -c '[ -s {}/joint_c.tsv ] || python3 $H/labels.py {} > {}/work/labels.log 2>&1 || echo FAILLABEL {}'; echo LABELS $(date +%T)
one(){ W=$1; a=$2; T=$W/tree; mkdir -p $T; [ -s $T/$a.nwk ] && return
  case $a in lastweek) C=$W/work/run_hpr1.precluster.tsv;; joint) C=$W/joint_c.tsv;; esac; I=$W/work/a1.tsv
  awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1{for(i=1;i<=NF;i++){if($i=="mutation_i")a=i;if($i=="mutation_j")b=i};print;next} ($a in k)&&($b in k)' $I $W/in/pairs.tsv > $T/pairs.$a.tsv
  P="--pairs $T/pairs.$a.tsv --hp-data $I --segments $W/in/segments.tsv --pair-weight 100"
  $B --hp-mode base $P run -i $I -c $C -o $T/run_$a -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$a.log 2>&1 && $B --hp-mode base $P map -i $T/run_$a -o $T/$a.tsv -t $T/$a.nwk > $T/map_$a.log 2>&1 || echo "FAIL $W $a"; }
export -f one; for a in lastweek joint; do for W in $D/q[0-4]/s*; do echo $W $a; done; done | xargs -P 45 -n 2 bash -c 'one "$@"' _; echo TREES $(date +%T)
