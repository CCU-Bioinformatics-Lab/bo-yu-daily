#!/bin/bash
# 保留集 871–890：floor vs ceil（PROTOCOL 追加 15:58，採用前看一次）
set -u
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for m in floor ceil; do for n in 3 5; do O=$B/run_hold_${m}_c$n
  bash $B/pre.sh $HC $D/subcn_$m/c$n $O 871 890; python3 $SC $D/subcn_$m/c$n $O 871 890 $O/score.tsv > $O/score.txt 2>&1; done; done
echo hold cn done
