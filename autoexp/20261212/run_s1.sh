#!/bin/bash
# S1 tuning: G8q, G8x, Q8 on o1000 cells (100x and 40x, purity 0.7/0.9)
C=/bip8_disk/boyu114/main_work/autoexp/20261212; export EXTCL='bash '$C'/cl.sh $1 $2 $3 $4'
for cfg in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do PAR=20 bash $C/run_cl2.sh ${cfg}_o1000 1000 "" "Q8 G8q G8x"; done
