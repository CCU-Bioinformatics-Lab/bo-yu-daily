#!/bin/bash
# Byte-identity and read-seed checks for diplosim readseed-20261214.
set -u
NEW=/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_rs/target/release/diplosim
OLD=/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_sd
T=/bip8_disk/boyu114/autoexp_20261214_data/noise/check
mkdir -p $T
ARGS="--n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2"
DEF="--n-snv 500 --read-length 20000 --n-sv 5"
for s in 3001 3045 3090; do
  for set in A B; do
    if [ $set = A ]; then a="$ARGS --n-clones 4"; else a="$DEF --n-clones 4"; fi
    $OLD $a --seed $s --out $T/old_${set}_$s 2>/dev/null
    $NEW $a --seed $s --out $T/new_${set}_$s 2>/dev/null
    if diff -r -q $T/old_${set}_$s $T/new_${set}_$s >/dev/null; then echo "unset $set seed $s: identical"; else echo "unset $set seed $s: DIFFER"; fi
    for r in 1 2; do $NEW $a --seed $s --read-seed $r --out $T/rs${r}_${set}_$s 2>/dev/null; done
    for f in $(cd $T/new_${set}_$s && find . -type f | sort); do
      st=""
      for o in rs1 rs2; do cmp -s $T/new_${set}_$s/$f $T/${o}_${set}_$s/$f && st="$st same" || st="$st diff"; done
      cmp -s $T/rs1_${set}_$s/$f $T/rs2_${set}_$s/$f && st="$st | rs1=rs2" || st="$st | rs1!=rs2"
      echo "  $set $s $f: unset-vs-rs1,rs2:$st"
    done
  done
done
