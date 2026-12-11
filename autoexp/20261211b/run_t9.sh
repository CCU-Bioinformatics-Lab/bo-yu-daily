#!/bin/bash
# T9 probe: mclust7 (fixed segment-aware + subclonal m<=2) on T7 inputs (o100 / E seeds 101-120), purity 0.7 and 0.9.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t9_cl.sh \$1 \$2 \$3"
for c in subwgd subloh submod E1 E2 E3 E4 E5; do for p in 0.7 0.9; do
  GRID=t7 PAR=20 bash $B/run_g5.sh ${c}_p${p}_o100 100 "unused" "F1m7 F0m7"
done; done
