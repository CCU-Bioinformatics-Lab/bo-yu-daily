#!/bin/bash
# H8/H9 (haploclone --precluster-segstate, HP / no HP) on existing cells (inputs reused). usage: run_h.sh GRID '<cell glob>'
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3"
for W in $D/$1/$2; do c=$(basename $W); off=${c##*_o}; GRID=$1 COV=0 PAR=30 bash $C/run_g3.sh $c $off "unused" "${FEATS:-H8 H9}"; done
