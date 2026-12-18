#!/bin/bash
# Realistic ONT read noise (HG008-calibrated settings of autoexp 20261215 run_so.sh) on the user's parameters (20 kb, 5 SNV/Mb, 40x).
# Sets: XX = the fixed 50 trees (same --seed, full-read mode), nhold = same trees as tune. Arms: hpr2 hpr1 sc4 (assume no read error) and
# m2b (same joint model with read and site error; frozen in 20261215, parameters PI 0.0084 RATE 0.442 R0 1.8 RV 4.72). usage: bash run.sh
set -u
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
FIX="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim(){ S=$1; s=$2; W=$X/sets/$S/s$s; mkdir -p $W/work; [ -s $W/in/pairs.tsv ] && return
  A="--n-clones 3 --n-snv 1000"; if [ $S = nhold ]; then o=$(( (s - 1) % 1000 )); if [ $o -lt 20 ]; then echo "clone T root 1.0 1000" > $W/work/d.tsv; A="--design $W/work/d.tsv"; else A="--n-clones $(( (o - 20) / 25 + 2 )) --n-snv 1000"; fi; fi
  $X/bin/diplosim_rs $A --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --artifact-frac 0 \
    --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads \
    --site-error-disp 2 --site-error-outlier-frac 0.013 --depth-disp 0.2 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "SIMFAIL $S $s"; }
m2b(){ W=$1; [ -s $W/k_m2b.txt ] && return; A7_RV=4.72 A7_ARM=m2b SC7_E=0.016 timeout 3600 python3 $R/autoexp/20261215/m2/m2b.py $W 0.014 > $W/work/m2b.log 2>&1 && tail -n +2 $W/m2b_map.tsv | cut -f2 | sort -u | wc -l > $W/k_m2b.txt || echo "m2bFAIL $W"; }
export -f sim m2b
{ for s in $(seq 24001 24120); do echo nhold $s; done; } | xargs -P 30 -n 2 bash -c 'sim "$@"' _
for S in nhold; do bash $R/autoexp/20261218/base/arms.sh $S; bash $R/autoexp/20261218/m6/run.sh 60 nhold; python3 $R/autoexp/20261218/m5/decide.py 0.05 m6a05 kpath6.tsv nhold
  ls -d $X/sets/$S/s* | xargs -P 45 -I{} bash -c 'm2b {}'; echo "SETDONE $S"; done
