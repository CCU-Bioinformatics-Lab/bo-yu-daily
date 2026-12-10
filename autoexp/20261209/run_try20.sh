#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_leak; HM=$D/bin/haploclone_main; HG=$D/bin/haploclone_gate; SC=autoexp/20261208b/score_clusters.py
for n in 3 5; do I=$D/hg008like/c$n; mkdir -p $I
  for s in $(seq 951 970); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --hp-rho 0.017 --hp-ref-leak 0.023 --seed $s --out $I/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $I/sim$s $I/in$s > /dev/null 2>&1; done
  for m in auto binomial r0.011 r0.017 gate0.011; do case $m in auto) X=""; HC=$HM;; binomial) X="--precluster-binomial"; HC=$HM;; r0.011) X="--precluster-rho 0.011"; HC=$HM;; r0.017) X="--precluster-rho 0.017"; HC=$HM;; gate0.011) X="--precluster-rho 0.011 --precluster-gate"; HC=$HG;; esac
    O=$B/run_try20_${m}_c$n; bash $B/pre.sh $HC $I $O 951 970 $X; python3 $SC $I $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done; done
echo try20 done
