#!/bin/bash
# M6d on given sets. usage: bash run6.sh <set...>   (env M6D_OFF=size|merge|seed for ablation)
export X=/bip8_disk/boyu114/autoexp_20261218_data H=/bip8_disk/boyu114/main_work/autoexp/20261218/real11 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export M6_PAR="$(awk '{print $4,$6,$8,$10}' $H/cal.txt)"; case "${M6D_OFF:-}" in size) F=kpath6d_nosize;; merge) F=kpath6d_nomerge;; seed) F=kpath6d_noseed;; *) F=kpath6d;; esac; export F
for S in "$@"; do ls -d $X/sets/$S/s*/in; done | sed 's,/in$,,' | xargs -P 60 -I{} sh -c "[ -s {}/$F.tsv ] || timeout 12000 python3 $H/m6d.py {} > {}/work/m6d.log 2>&1 || echo FAIL {}"; echo "DONE $F $*"
