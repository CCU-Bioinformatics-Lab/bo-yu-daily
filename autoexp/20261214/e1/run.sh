#!/bin/bash
# E1 ceiling scan: tuning seeds 3001-3120 (K 3/4/5), ONT-like errors, variants: ont111 (111 kb), ont80 (80x, 36 kb).
# Arms: orc/orcfix (d1/oracle_arm.py; true params), sc7 (frozen, skipped for ont111 unless SC7=1). usage: bash run.sh <setting>
set -u
D=/bip8_disk/boyu114/autoexp_20261214_data/tune; B=/bip8_disk/boyu114/autoexp_20261214_data/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261214; Y=$R/autoexp/20261213b
S=$1; case $S in ont111) L=111000; C=40;; ont80) L=36000; C=80;; ont) L=36000; C=40;; esac
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_err --n-clones $(kof $1) --n-snv 1000 --coverage $C --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length $L --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.026 --read-ref-to-alt 0.006 \
    --seed $1 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
orc() { W=$D/$S/s$1; [ -s $W/orcfix_map.nwk ] || SC7_E=0.028 python3 $X/d1/oracle_arm.py $W 0.026 > /dev/null 2>&1 || echo s$1 orcFAIL; }
sc7() { W=$D/$S/s$1; [ -s $W/sc7_map.nwk ] || SC7_E=0.028 timeout 3600 python3 $Y/r3/sc7_na.py $W 0.026 > $W/work/sc7.log 2>&1 || echo s$1 sc7FAIL; }
export -f kof sim orc sc7; export D B R X Y S L C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 3001 3120 | xargs -P 20 -I{} bash -c 'sim {}'
seq 3001 3120 | xargs -P 20 -I{} bash -c 'orc {}'
[ "$S" = ont111 ] && [ "${SC7:-0}" != 1 ] || seq 3001 3120 | xargs -P 20 -I{} bash -c 'sc7 {}'
echo done
