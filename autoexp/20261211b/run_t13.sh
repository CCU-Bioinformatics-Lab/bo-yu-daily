#!/bin/bash
# T13 probe: F1m7 with noisy segment fractions (sd 0.05, 0.10; 10% of subclonal segments missed) on held-out t8 inputs.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t13_cl.sh \$1 \$2 \$3"
for n in subloh_p0.7_o200 subloh_p0.9_o200 submod_p0.7_o200 submod_p0.9_o200 subwgd_p0.9_o200 E2cmf_p0.9_o100 E3cmf_p0.9_o100 E3cmf_p0.7_o100; do
  O=${n##*_o}; GRID=t8 PAR=20 bash $B/run_g5.sh $n $O "unused" "F1m7n05 F1m7n10"
done
