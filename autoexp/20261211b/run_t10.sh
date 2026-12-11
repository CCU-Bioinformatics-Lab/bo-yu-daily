#!/bin/bash
# T10 (T9 promoted): mclust7 F1m7/F0m7 on held-out T8 inputs: random trees o200+o300 (all purities) and
# --constant-multiplicity false grids (sublohcmf/submodcmf o200; E1-E3cmf seeds 101-120).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t9_cl.sh \$1 \$2 \$3"
for W in /bip8_disk/boyu114/autoexp_20261211b_data/t8/*; do
  n=$(basename $W); O=${n##*_o}
  GRID=t8 PAR=20 bash $B/run_g5.sh $n $O "unused" "F1m7 F0m7"
done
