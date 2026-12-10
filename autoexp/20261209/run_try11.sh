#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_hprho; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for r in 0.006 0.012; do for n in 3 5; do mkdir -p $D/hprho_$r/c$n
  for s in $(seq 951 970); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --hp-rho $r --seed $s --out $D/hprho_$r/c$n/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $D/hprho_$r/c$n/sim$s $D/hprho_$r/c$n/in$s > /dev/null 2>&1; done
  for m in auto 0.006 0.012 0.02; do X=""; [ $m != auto ] && X="--precluster-rho $m"
    O=$B/run_try11_r${r}_${m}_c$n; bash $B/pre.sh $HC $D/hprho_$r/c$n $O 951 970 $X; python3 $SC $D/hprho_$r/c$n $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done; done; done
echo try11 done
