#!/bin/bash
# baselines + identifiability for the opening sets (sequential, <= 50 processes)
H=$(dirname "$(readlink -f "$0")")
for s in fix r1 r2 r3 r4 tune; do bash $H/arms.sh $s; bash $H/../score/ident.sh $s; done; echo ALLDONE
