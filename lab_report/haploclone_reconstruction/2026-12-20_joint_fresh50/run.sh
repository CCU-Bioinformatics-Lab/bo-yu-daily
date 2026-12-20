#!/bin/bash
# 50 fresh trees, fixed parameters, frozen methods; rules in README.md. usage: bash run.sh
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export B=/bip8_disk/boyu114/feature_eval_20261212_data/bin/haploclone_main L=$R/lab_report/haploclone_reconstruction; export J=$L/2026-12-19_joint_same_reads N=$L/2026-12-20_joint_fresh50; ulimit -v 8000000
sim(){ q=$1; s=$2; W=$X/sets/fresh$q/s$s; mkdir -p $W/work $W/tree; [ -s $W/in/pairs.tsv ] && return
  $X/bin/diplosim_rs --n-clones 3 --n-snv 1000 --seed $s --read-seed $((95000+q*1000000+s)) --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 \
    --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1 || echo "SIMFAIL $q $s"; }
one(){ q=$1; s=$2; W=$X/sets/fresh$q/s$s; T=$W/tree
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv
  python3 -I $L/2026-12-15_pairs_only/hp_counts.py $W/work/a1.tsv $T/in_hp.tsv > $T/hp_counts.log 2>&1
  [ -s $W/work/run_hpr1.precluster.tsv ] || $X/bin/haploclone_minalt --hp-mode base run -i $W/work/a1.tsv -o $W/work/run_hpr1 --precluster-min-alt 1 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/work/hpr1.log 2>&1
  [ -s $W/kpath_joint.tsv ] || timeout 14000 python3 $J/joint_clean.py $W > $W/work/joint.log 2>&1 || { echo "JOINTFAIL $q $s"; mv $W/kpath_joint.tsv $W/kpath_partial.tsv 2>/dev/null; }
  [ -s $W/joint_c.tsv ] || [ ! -s $W/kpath_joint.tsv ] || python3 $J/labels.py $W > $W/work/labels.log 2>&1 || echo "LABELFAIL $q $s"
  awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1{for(i=1;i<=NF;i++){if($i=="mutation_i")a=i;if($i=="mutation_j")b=i};print;next} ($a in k)&&($b in k)' $W/work/a1.tsv $W/in/pairs.tsv > $T/pairs.tsv
  for a in "lastweek vaf 100" "joint vaf 100" "joint hp 1" "joint vaf 1"; do set -- $a; n=$1_$2$3; [ -s $T/$n.nwk ] && continue
    case $1 in lastweek) C=$W/work/run_hpr1.precluster.tsv;; *) C=$W/joint_c.tsv;; esac; [ -s $C ] || continue; case $2 in vaf) I=$W/work/a1.tsv;; hp) I=$T/in_hp.tsv;; esac
    P="--pairs $T/pairs.tsv --hp-data $W/work/a1.tsv --segments $W/in/segments.tsv --pair-weight $3"
    $B --hp-mode base $P run -i $I -c $C -o $T/run_$n -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$n.log 2>&1 && $B --hp-mode base $P map -i $T/run_$n -o $T/$n.tsv -t $T/$n.nwk > $T/map_$n.log 2>&1 || echo "FAIL $q $s $n"; done; }
export -f sim one; date +%T
seq 31001 31100 | xargs -P 45 -I{} bash -c 'sim 0 {}'
python3 - > $N/seeds.txt <<'P'
import csv,os
lin,br=[],[]
for s in range(31001,31101):
    p=f"{os.environ['X']}/sets/fresh0/s{s}/in/truth_tree.tsv"
    if not os.path.exists(p): continue
    kids={}
    for r in csv.DictReader(open(p),delimiter='\t'): kids.setdefault(r['parent'],[]).append(r['clone'])
    (br if any(len(v)>=2 for k,v in kids.items() if k!='root') else lin).append(s)
print(*(lin[:25]+br[:25]))
P
echo "SEEDS $(wc -w < $N/seeds.txt)"
for q in 1 2 3 4; do for s in $(cat $N/seeds.txt); do echo $q $s; done; done | xargs -P 45 -n 2 bash -c 'sim "$@"' _; echo "SIMDONE $(date +%T)"
for q in 0 1 2 3 4; do for s in $(cat $N/seeds.txt); do echo $q $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _; echo "ALLDONE $(date +%T)"
