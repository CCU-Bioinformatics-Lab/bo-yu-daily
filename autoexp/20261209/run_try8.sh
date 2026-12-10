#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_siterho; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for r in 0.008 0.016; do for n in 3 5; do mkdir -p $D/siterho_$r/c$n
  for s in $(seq 951 970); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --site-rho $r --seed $s --out $D/siterho_$r/c$n/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $D/siterho_$r/c$n/sim$s $D/siterho_$r/c$n/in$s > /dev/null 2>&1; done
  for m in auto x0.5 x1 x2; do X=""; [ $m != auto ] && X="--precluster-rho $(python3 -c "print(round($r*${m#x},6))")"
    O=$B/run_try8_r${r}_${m}_c$n; bash $B/pre.sh $HC $D/siterho_$r/c$n $O 951 970 $X; python3 $SC $D/siterho_$r/c$n $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done; done; done
echo try8 done
