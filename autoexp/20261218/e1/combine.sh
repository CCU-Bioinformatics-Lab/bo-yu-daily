#!/bin/bash
# Current method (HP clustering + frozen pair rule, COST 10) on all SNVs with alt >= 1, for the fixed 50 and the 50 newer trees (seeds 1001+).
# Zero-truncated likelihood (--precluster-min-alt 1 = default). usage: bash combine.sh > combine.tsv  (set seed truthK HP rule)
export D=/bip8_disk/boyu114/feature_eval_20261212_data L=/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-17_bayes_k
export OMP_NUM_THREADS=2 RAYON_NUM_THREADS=2
one(){ st=$1; s=$2; if [ $st = old ]; then I=$D/pairs/s$s/in; else I=$D/bayesk_20261217/fresh/s$s/in; fi; W=$D/bayesk_20261217/alt1/$st/s$s; mkdir -p $W
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $I/data_hp.tsv > $W/data_hp.tsv
  $D/bin/haploclone_minalt --hp-mode base run -i $W/data_hp.tsv -o $W/run --precluster-min-alt 1 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/log 2>&1
  k=$(awk -F'\t' 'NR==FNR{c[$1]=$2;next} FNR>1{n[c[$1]]++} END{for(i in n)if(n[i]>=5)k++;print k}' $I/truth.tsv $W/data_hp.tsv)
  echo -e "$st\t$s\t$k\t$(python3 $L/pair_rule.py $I $W/data_hp.tsv $W/run.precluster.tsv | tr ' ' '\t')"; }
export -f one
{ cut -d' ' -f1 $L/result_minalt.txt | grep -E '^[0-9]+$' | sed 's/^/old /'; tr ' ' '\n' < $L/fresh_seeds.txt | sed '/^$/d;s/^/fresh /'; } | xargs -P 40 -n 2 bash -c 'one "$@"' _
