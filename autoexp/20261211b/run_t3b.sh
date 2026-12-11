#!/bin/bash
# T3b (verify_1 missing control): same clusterer (mclust2) with/without HP at 40x and 100x, plus partial phasing at 100x. Reuses t3 in/.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t3b_cl.sh \$1 \$2 \$3"
for O in 100 200; do for c in cn11 cnmod submod; do for p in 0.5 0.7; do
  GRID=t3 PAR=15 bash $B/run_g2.sh ${c}_p${p}_c40_o$O $O "unused" "F0m2 F1m2"
  GRID=t3 PAR=15 bash $B/run_g2.sh ${c}_p${p}_c100_o$O $O "unused" "F0m2 F1m2 F1m2sr75 F1m2sr50"
done; done; done
