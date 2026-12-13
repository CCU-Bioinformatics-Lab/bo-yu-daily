#!/bin/bash
# IDP2 data: first-holdout trees (seeds 2001-2120, K 3/4/5 by 40s), settings as hold/run.sh L36 / L111,
# plus HP mis-tagging only (--noise-profile ont => hp_mistag 0.002; --artifact-frac 0 => no artefact SNVs)
# and --pair-read-error 0.026. Output $D/idp2/<set>/s<seed>/in.
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
cfg() { case $1 in L36) echo "--read-length 36000 --snvs-per-mb 5.3";; L111) echo "--read-length 111000 --snvs-per-mb 5.3";; esac; }
kof() { if [ $1 -le 2040 ]; then echo 3; elif [ $1 -le 2080 ]; then echo 4; else echo 5; fi; }
sim() { S=$1; s=$2; W=$D/idp2/$S/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones $(kof $s) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 $(cfg $S) \
    --noise-profile ont --artifact-frac 0 --pair-read-error 0.026 --seed $s --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
export -f cfg kof sim; export D B R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for S in L36 L111; do for s in $(seq 2001 2120); do echo "$S $s"; done; done | xargs -P 25 -n 2 bash -c 'sim $0 $1'
echo done
