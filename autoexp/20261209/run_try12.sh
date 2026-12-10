#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_leak; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for r in 0.006 0.012; do for n in 3 5; do I=$D/leak_r$r/c$n; mkdir -p $I
  for s in $(seq 951 970); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --hp-rho $r --hp-ref-leak 0.023 --seed $s --out $I/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $I/sim$s $I/in$s > /dev/null 2>&1; done
  for m in auto 0.006 0.012 0.02; do X=""; [ $m != auto ] && X="--precluster-rho $m"
    O=$B/run_try12_r${r}_${m}_c$n; bash $B/pre.sh $HC $I $O 951 970 $X; python3 $SC $I $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done; done; done
echo try12 done
