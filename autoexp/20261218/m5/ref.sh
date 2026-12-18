#!/bin/bash
# Labelled reference sample for the error model: 30 trunk-only trees (seeds 23001-23030, used for nothing else), same noise as noise/run.sh
X=/bip8_disk/boyu114/autoexp_20261218_data; export X R=/bip8_disk/boyu114/main_work
one(){ W=$X/sets/nref/s$1; mkdir -p $W/work; echo "clone T root 1.0 1000" > $W/work/d.tsv; $X/bin/diplosim_rs --design $W/work/d.tsv --seed $1 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 2 --site-error-outlier-frac 0.013 --depth-disp 0.2 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }
export -f one; seq 23001 23030 | xargs -P 15 -I{} bash -c 'one {}'
