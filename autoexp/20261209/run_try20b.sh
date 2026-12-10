#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HG=$D/bin/haploclone_gate; HM=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for n in 3 5; do I=$D/hg008like/c$n
  O=$B/run_try20_gate0.017_c$n; bash $B/pre.sh $HG $I $O 951 970 --precluster-rho 0.017 --precluster-gate; python3 $SC $I $O 951 970 $O/score.tsv > $O/score.txt 2>&1
  bash $B/precluster_trunkrho.sh $HM $I $B/run_try20_trunkrho_c$n 951 970; done
echo try20b done
