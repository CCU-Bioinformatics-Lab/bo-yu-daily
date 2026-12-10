#!/bin/bash
# PROTOCOL addendum 4: per-line truncal share and seeds.  usage: sim_bulk2.sh <bin> <line> <config> "<extra args>"
# diplosim aborts on a duplicate CHR/POS draw for some seeds (CONIPHER assert); then retry with seed + 100.
BIN=$1; L=$2; C=$3; EXTRA=$4
O=/bip8_disk/boyu114/autoexp_20261210_data/simbulk2
case $L in HG008) cov=50; tr=0.92; k=1;; HCC1395) cov=86; tr=0.66; k=2;; H2009) cov=78; tr=0.95; k=3;; HCC1937) cov=142; tr=0.51; k=4;; H1437) cov=64; tr=0.88; k=5;; esac
for s in 1 2 3; do
  [ -f $O/${L}_${C}_s$s/diplosim.tsv ] && continue
  for t in 0 100 200; do
    $BIN --n-clones 3 --n-snv 6000 --prop-truncal-snvs $tr --coverage $cov --min-tumour-purity 1 --max-tumour-purity 1 \
         --seed $((1000*k+s+t)) --out $O/${L}_${C}_s$s $EXTRA > /dev/null 2>&1 && break
  done
  [ -f $O/${L}_${C}_s$s/diplosim.tsv ] || echo "fail $L $C s$s"
done
