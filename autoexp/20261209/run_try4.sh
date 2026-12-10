#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main
for r in 0.003 0.006 0.01 0.02; do for f in 0.5 0.7 1.4 2; do v=$(python3 -c "print(round($r*$f,6))")
  O=$B/run_try4_r${r}_x$f; bash $B/pre.sh $HC $D/noise_r$r/c3 $O 951 970 --precluster-rho $v
  python3 autoexp/20261208b/score_clusters.py $D/noise_r$r/c3 $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done; done
for v in 0.003 0.006 0.01 0.02; do O=$B/run_try4_r0_fix$v; bash $B/pre.sh $HC $D/noise_r0/c3 $O 951 970 --precluster-rho $v
  python3 autoexp/20261208b/score_clusters.py $D/noise_r0/c3 $O 951 970 $O/score.tsv > $O/score.txt 2>&1; done
echo try4 done
