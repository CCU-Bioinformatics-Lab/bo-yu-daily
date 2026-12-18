#!/bin/bash
# Fresh validation of the frozen pair rule (pair_rule.py): same generator and fixed parameters as page 8 (3 clones, 1000 SNV,
# 40x, purity 1, 20 kb, 5 SNV/Mb, no noise), seeds 1001-1100; first 25 linear + 25 branching in seed order (as run_balanced.sh).
# alt>=2 filter, haploclone precluster-minalt-20261217 --precluster-min-alt 2, then the rule. Clustering only.
set -u
cd "$(dirname "$0")"
D=/bip8_disk/boyu114/feature_eval_20261212_data; O=$D/bayesk_20261217/fresh; R=/bip8_disk/boyu114/main_work
gen() { s=$1; W=$O/s$s; mkdir -p $W
  [ -s $W/in/pairs.tsv ] || { $D/bin/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --seed $s --out $W/sim > $W/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null 2>&1; } ; }
export -f gen; export D O R
seq 1001 1100 | xargs -P 30 -I{} bash -c 'gen {}'
python3 - <<'PY' > fresh_seeds.txt
import csv,os
O='/bip8_disk/boyu114/feature_eval_20261212_data/bayesk_20261217/fresh'
lin,br=[],[]
for s in range(1001,1101):
    p=f'{O}/s{s}/in/truth_tree.tsv'
    if not os.path.exists(p): continue
    t=list(csv.DictReader(open(p),delimiter='\t')); kids={}
    for r in t: kids.setdefault(r['parent'],[]).append(r['clone'])
    (br if any(len(v)>=2 for k,v in kids.items() if k!='root') else lin).append(s)
print(' '.join(map(str,lin[:25]+br[:25])))
PY
for s in $(cat fresh_seeds.txt); do W=$O/s$s
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="alt_counts")c=i; print; next} $c>=2' $W/in/data_hp.tsv > $W/data_hp.alt2.tsv
  OMP_NUM_THREADS=8 $D/bin/haploclone_minalt --hp-mode base run -i $W/data_hp.alt2.tsv -o $W/run_m2 --precluster-min-alt 2 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/run_m2.log 2>&1
  echo "$s $(python3 pair_rule.py $W/in $W/data_hp.alt2.tsv $W/run_m2.precluster.tsv)"
done > result_fresh.txt
echo done
