#!/bin/bash
# T7: PyClone-VI on own-HP reads (P1v) vs PyClone-VI on total reads (F0b) on existing cells (inputs reused; no deletion).
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl2.sh \$1 \$2 \$3"
for spec in "rd RD_c100_*_o400" "m1 E1_c100_*" "rd RD_c100_*_o[56]00" "m2 E[123]_c100_*"; do set -- $spec
  for W in $D/$1/$2; do c=$(basename $W); off=${c##*_o}; GRID=$1 COV=0 PAR=30 bash $C/run_g5.sh $c $off unused "P1v F0b"; done; done
