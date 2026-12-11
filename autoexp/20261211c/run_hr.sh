#!/bin/bash
# H8r (haploclone --precluster-segstate --precluster-rho 0.01) vs H8, with/without pairs in the tree (K...p), on RD pair cells.
# runner v5 / m1_cl2.sh: no file deletion. usage: run_hr.sh '<cell glob under rdp>'
C=/bip8_disk/boyu114/main_work/autoexp/20261211c
export EXTCL="bash $C/m1_cl2.sh \$1 \$2 \$3"
for W in /bip8_disk/boyu114/autoexp_20261211c_data/rdp/$1; do c=$(basename $W); off=${c##*_o}; GRID=rdp COV=0 PAR=30 bash $C/run_g5.sh $c $off unused "H8 H8r KH8p KH8rp"; done
