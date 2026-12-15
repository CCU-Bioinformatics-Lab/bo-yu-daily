#!/bin/bash
# C4 probe: what depth makes VAF-only A7 match A7 with pairs at 40x? (pair value in depth units). Same as c2/run2.sh with --coverage COV.
# Settings: L in {36000,108000} x density in {5.3,20}/Mb; 30 trees (seeds 5001-5030: K3 5001-5010, K4 5011-5020, K5 5021-5030);
# same noise as base/run.sh. Arms: a7c (A7, Rv 4.72) and a7v (same data with pairs.tsv emptied = VAF/HP only).
# run2: VAF-only arm keeps ONE pair row with all counts 0 (A7 cannot run with an empty pair table; zero counts add nothing).
# usage: bash run.sh <L> <dens> <cov> [parallel]
set -u
L=$1; DEN=$2; COV=$3; P=${4:-16}; S=c4_L${L}_d${DEN}_c${COV}; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261214
kof() { o=$(( $1 - 5001 )); if [ $o -lt 10 ]; then echo 3; elif [ $o -lt 20 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_rs --n-clones $(kof $1) --n-snv 1000 --coverage $COV --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length $L --snvs-per-mb $DEN --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2 \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }
  V=$D/${S}_v/s$1; mkdir -p $V/work $V/in; cp $W/in/*.tsv $V/in/; { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==2{printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3}' $W/in/pairs.tsv; } > $V/in/pairs.tsv; }
arm() { W=$1; N=$2; [ -s $W/${N}_map.nwk ] || A7_RV=4.72 A7_ARM=$N SC7_E=0.016 timeout 2700 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/$N.log 2>&1 || echo $W ${N}FAIL; }
export -f kof sim arm; export L DEN COV S D B R X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 5001 5030 | xargs -P 16 -I{} bash -c 'sim {}'
for s in $(seq 5001 5030); do echo "$D/$S/s$s a7c"; echo "$D/${S}_v/s$s a7c"; done | xargs -P $P -L1 bash -c 'arm $0 $1'
echo done
