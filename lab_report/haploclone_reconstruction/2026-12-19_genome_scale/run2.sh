#!/bin/bash
# Same trees, same SNV density (5 per Mb), depth 40x, 20 kb reads, no read errors; only the genome size changes: 1000 SNVs = 200 Mb (sets q0-q4) -> x5 = 1 Gb, x15 = 3 Gb.
# Question (user 2026-12-19): can the 11 trees of slide 9 be solved. usage: run.sh <factor> "<trees>" "<draws>"
export F=$1 X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main J=$R/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads; ulimit -v 14000000
one(){ s=$1; q=$2; W=$X/sets/g$F/q$q/s$s; mkdir -p $W/work $W/tree; T=$W/tree; O=$X/sets/q0/s$s
  if [ ! -s $W/work/a1.tsv ]; then
    python3 - $O $F > $W/design.tsv <<'P'
import csv,sys
O,F=sys.argv[1],int(sys.argv[2]); t=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
n={r['Child']:int(r['SNVs']) for r in t(O+'/work/sim/diplosim_treeedges.tsv')}; tr=t(O+'/in/truth_tree.tsv'); done=[]; root=[r for r in tr if r['parent']=='root'][0]; n.setdefault(root['clone'],1000-sum(n.values()))
while len(done)<len(tr):
    for r in tr:
        if r['clone'] not in done and (r['parent']=='root' or r['parent'] in done): print('clone','c'+r['clone'],'root' if r['parent']=='root' else 'c'+r['parent'],r['true_ccf'],n[r['clone']]*F,sep='\t'); done.append(r['clone'])
P
    $X/bin/diplosim_rs --design $W/design.tsv --seed $((s*100+q+${SO:-0})) --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --read-patterns \
      --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1 || { echo "SIMFAIL $s $q"; return; }
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv
    python3 -I $J/../2026-12-15_pairs_only/hp_counts.py $W/work/a1.tsv $T/in_hp.tsv; fi
  [ -s $W/work/run_hpr1.precluster.tsv ] || $X/bin/haploclone_minalt --hp-mode base run -i $W/work/a1.tsv -o $W/work/run_hpr1 --precluster-min-alt 1 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/work/hpr1.log 2>&1
  [ -n "$SKIPJ" ] || [ -s $W/joint_c.tsv ] || { /usr/bin/time -f "%es %MKB" timeout 14000 python3 $J/joint_clean.py $W > $W/work/joint.log 2>&1 && python3 $J/labels.py $W > $W/work/labels.log 2>&1 || echo "JOINTFAIL $s $q"; }
  for a in "lastweek vaf 100" "joint vaf 100" "joint hp 1" "lastweek hp 1"; do set -- $a; n=$1_$2$3; [ -s $T/$n.nwk ] && continue
    case $1 in lastweek) C=$W/work/run_hpr1.precluster.tsv;; *) C=$W/joint_c.tsv;; esac; [ -s $C ] || continue; case $2 in vaf) I=$W/work/a1.tsv;; hp) I=$T/in_hp.tsv;; esac
    awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1{for(i=1;i<=NF;i++){if($i=="mutation_i")a=i;if($i=="mutation_j")b=i};print;next} ($a in k)&&($b in k)' $W/work/a1.tsv $W/in/pairs.tsv > $T/pairs.tsv
    P="--pairs $T/pairs.tsv --hp-data $W/work/a1.tsv --segments $W/in/segments.tsv --pair-weight $3"
    $B --hp-mode base $P run -i $I -c $C -o $T/run_$n -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$n.log 2>&1 && $B --hp-mode base $P map -i $T/run_$n -o $T/$n.tsv -t $T/$n.nwk > $T/map_$n.log 2>&1 || echo "FAIL $s $q $n"; done; }
export -f one; date +%T; for s in $2; do for q in $3; do echo $s $q; done; done | xargs -P ${P:-28} -n 2 bash -c 'one "$@"' _; date +%T; echo DONE
