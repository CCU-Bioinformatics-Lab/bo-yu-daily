#!/bin/bash
R=/bip8_disk/boyu114/main_work; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 M6_PAR="$(awk '{print $4,$6,$8,$10}' $R/autoexp/20261218/real11/cal.txt)"
for s in "$@"; do ls -d /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*/in | sed 's,/in$,,'; done | xargs -P 40 -I{} python3 $R/autoexp/20261218/score/ident_c.py {}; echo CEILDONE
