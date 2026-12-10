#!/bin/bash
# 目標 B 基線：每個 ρ 組跑 (auto) 預設、(true) --precluster-rho 真值；3／5 clone seed 951–970
set -u
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for r in 0 0.003 0.006 0.01 0.02; do for n in 3 5; do IN=$D/noise_r$r/c$n
  for m in auto true; do X=""; [ $m = true ] && [ $r != 0 ] && X="--precluster-rho $r"; [ $m = true ] && [ $r = 0 ] && continue
    O=$B/run_rho_${m}_r${r}_c$n; bash $B/pre.sh $HC $IN $O 951 970 $X; python3 $SC $IN $O 951 970 $O/score.tsv > $O/score.txt 2>&1
    grep -h "rho" $O/r_s*.log | head -0; done; done; done
echo rho base done
