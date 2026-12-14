#!/bin/bash
# Default-off check: sv-link branch binary vs frozen main d3e4d2c, all outputs byte-identical.
B=/bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_sv/target/release/diplosim
M=/bip8_disk/boyu114/autoexp_20261213b_data/bin/diplosim_main
T=/bip8_disk/boyu114/autoexp_20261213b_data/s1/check
mkdir -p $T
ok=0; i=0
for s in 1 5 22; do
  for args in "--n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5" \
              "--n-clones 4 --n-snv 1000 --coverage 40 --read-length 30000 --snvs-per-mb 25 --noise-profile ont --pair-read-error 0.01"; do
    i=$((i+1))
    $B $args --seed $s --out $T/a$i --name x >/dev/null 2>&1
    $M $args --seed $s --out $T/b$i --name x >/dev/null 2>&1
    if diff -r $T/a$i $T/b$i >/dev/null; then ok=$((ok+1)); else echo "DIFF seed $s $args"; fi
  done
done
echo "identical=$ok/$i"
