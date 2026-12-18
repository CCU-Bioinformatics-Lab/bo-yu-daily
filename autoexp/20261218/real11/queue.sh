#!/bin/bash
# after real11 and b1: ceilings for the new noise, then the holdout chold with M6c and B1c
R=/bip8_disk/boyu114/main_work; X=/bip8_disk/boyu114/autoexp_20261218_data; J=$R/autoexp/20261218/jobs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 M6_PAR="$(awk '{print $4,$6,$8,$10}' $R/autoexp/20261218/real11/cal.txt)"
until [ -f $J/real11.exit ] && [ -f $J/b1.exit ]; do sleep 20; done
for s in cfix ctune; do ls -d $X/sets/$s/s*/in | sed 's,/in$,,'; done | xargs -P 60 -I{} python3 $R/autoexp/20261218/score/ident_c.py {}; echo CEILDONE
bash $R/autoexp/20261218/real11/run.sh chold; bash $R/autoexp/20261218/b1/go.sh chold $R/autoexp/20261218/b1/noise_c.npz; echo ALLDONE
