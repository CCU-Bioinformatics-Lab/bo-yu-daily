#!/bin/bash
# S1 step 3: simulate the 50 tuning trees with SVs (diplosim sv-link-20261213b c2c6e31; SNV outputs = main d3e4d2c).
# Grid: (read length, SNVs/Mb) in {20kb/5, 36kb/5.3, 111kb/5.3} x --n-sv in {5, 26, 260}. Output $D/s1/sim/<L>_<nsv>/s<seed>/
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data
B=$D/src/diplosim_sv/target/release/diplosim
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  L=$1; dens=$2; n=$3; s=$4; O=$D/s1/sim/${L}_${n}/s$s
  [ -s $O/x_info.tsv ] && return
  $B --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
     --read-length $L --snvs-per-mb $dens --seed $s --n-sv $n --out $O --name x > /dev/null 2>&1 || echo "FAIL $L $n $s"
}
export -f one; export D B
for cfg in "20000 5" "36000 5.3" "111000 5.3"; do for n in 5 26 260; do for s in $SEEDS; do echo "$cfg $n $s"; done; done; done \
  | xargs -P 20 -n 4 bash -c 'one $0 $1 $2 $3'
echo done
