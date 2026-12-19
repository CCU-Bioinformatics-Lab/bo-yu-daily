#!/bin/bash
# Fixed 50 trees, no read errors, per-SNV HP counts and read pairs counted from the SAME simulated reads (--read-patterns, full mode with all error rates 0).
# 5 read draws q0-q4. Arms: hpr1 (HP clustering k_hp1 + pair rule k_hpr1), joint, joint without pairs.
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export H=$R/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads; ulimit -v 8000000
FIX="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim(){ q=$1; s=$2; W=$X/sets/q$q/s$s; mkdir -p $W/work; [ -s $W/in/pairs.tsv ] && return
  $X/bin/diplosim_rs --n-clones 3 --n-snv 1000 --seed $s --read-seed $((95000+q*1000+s)) --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 \
    --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "SIMFAIL $q $s"; }
one(){ W=$1; a=$2; case $a in joint) [ -s $W/kpath_joint.tsv ] || timeout 7000 python3 $H/joint_clean.py $W > $W/work/joint.log 2>&1 || echo "FAIL $W $a";;
  nopair) [ -s $W/kpath_joint_nopair.tsv ] || NOPAIR=1 timeout 7000 python3 $H/joint_clean.py $W > $W/work/jointnp.log 2>&1 || echo "FAIL $W $a";; esac; }
export -f sim one
for q in 0 1 2 3 4; do for s in $FIX; do echo $q $s; done; done | xargs -P 30 -n 2 bash -c 'sim "$@"' _; echo SIMDONE
for q in 0 1 2 3 4; do sed 's/^for a in hpr2 hpr1 sc4/for a in hpr1/; s/-P 50/-P 40/' $R/autoexp/20261218/base/arms.sh | bash -s q$q; done; echo ARMSDONE
for a in joint nopair; do for q in 0 1 2 3 4; do for s in 24 28 4 42 10 39 25 34 60; do echo $X/sets/q$q/s$s $a; done; done; done | xargs -P 45 -n 2 bash -c 'one "$@"' _; echo NINEDONE
for a in joint nopair; do for q in 0 1 2 3 4; do for s in $FIX; do echo $X/sets/q$q/s$s $a; done; done; done | xargs -P 45 -n 2 bash -c 'one "$@"' _; echo ALLDONE
