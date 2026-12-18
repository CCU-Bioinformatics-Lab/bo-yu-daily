#!/bin/bash
# X4: does site-level error noise cap VAF information? Same trees (seeds 3001-3120), NO --site-error-disp (depth-disp kept),
# coverage 40 or 80; VAF-only (one zero pair row) A7 with Rv 0 (= binomial VAF model, matching the data). usage: bash run.sh <cov>
set -u
C=$1; S=nsd$C; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261214
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
one() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_rs --n-clones $(kof $1) --n-snv 1000 --coverage $C --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null
    { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==2{printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3}' $W/in/pairs.tsv; } > $W/in/p0 && mv $W/in/p0 $W/in/pairs.tsv; }
  [ -s $W/a7r0_map.nwk ] || A7_RV=0 A7_ARM=a7r0 SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7r0.log 2>&1 || echo s$1 FAIL; }
export -f kof one; export C S D B R X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 30 -I{} bash -c 'one {}'
echo done
