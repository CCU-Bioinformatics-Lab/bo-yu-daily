#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_leak; HM=$D/bin/haploclone_main; HG=$D/bin/haploclone_gate; SC=autoexp/20261208b/score_clusters.py
for n in 3 5; do I=$D/hg008type/c$n; mkdir -p $I
  for s in $(seq 1001 1020); do $DS --n-clones $n --n-snv 1000 --coverage 52 --min-tumour-purity 1 --max-tumour-purity 1 --hp-rho 0.020 --hp-ref-leak 0.027 --seed $s --out $I/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $I/sim$s $I/in$s > /dev/null 2>&1; done
  O=$B/run_try23_auto_c$n; bash $B/pre.sh $HM $I $O 1001 1020; python3 $SC $I $O 1001 1020 $O/score.tsv > $O/score.txt 2>&1
  for r in 0.008 0.011 0.014 0.017 0.020 0.024; do O=$B/run_try23_gate${r}_c$n; bash $B/pre.sh $HG $I $O 1001 1020 --precluster-rho $r --precluster-gate; python3 $SC $I $O 1001 1020 $O/score.tsv > $O/score.txt 2>&1; done; done
echo try23 done
