#!/bin/bash
# T15 probe (outer_2 B): mclust8 on E5 (clonal WGD design) at 40/100/200x, regression E0 c200, E3 (t7, LOH), subloh/submod t8 p0.9 o200.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t15_cl.sh \$1 \$2 \$3"
for n in E5_c200_p0.5_o100 E5_c200_p0.7_o100 E5_c200_p0.9_o100 E5_c100_p0.5_o100 E5_c100_p0.7_o100 E5_c100_p0.9_o100 E0_c200_p0.7_o100 E0_c200_p0.9_o100 E5_c40_p0.7_o100 E5_c40_p0.9_o100; do
  GRID=t11 PAR=25 bash $B/run_g5.sh $n 100 "unused" "F1m8 F0m8"; done
for n in E3_p0.7_o100 E3_p0.9_o100 E2_p0.9_o100; do GRID=t7 PAR=25 bash $B/run_g5.sh $n 100 "unused" "F1m8"; done
for n in subloh_p0.9_o200 submod_p0.9_o200; do GRID=t8 PAR=25 bash $B/run_g5.sh $n 200 "unused" "F1m8"; done
