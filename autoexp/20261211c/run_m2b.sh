#!/bin/bash
# M2b (redteam1): on the existing M2 cells add (with the multi-start clusterers, SURPRISES 3) L8s S9s T9s, F0b (PyClone-VI binomial, standard no-HP baseline), U8s (LR CN + HP, 10% SNVs unphased).
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" GRID=m2 LMB=5
for W in $D/m2/*; do c=$(basename $W); cov=${c#*_c}; cov=${cov%%_*}; COV=$cov PAR=30 bash $C/run_g.sh $c 300 "unused" "L8s S9s T9s U8s F0b"; done
