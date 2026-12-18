#!/bin/bash
# Simulated sets, user's fixed parameters (1000 SNV, purity 1, 40x, 20 kb, 5 SNV/Mb, 1+1, SNV only, no read error).
# usage: bash gen.sh <set>   sets: fix r1 r2 r3 r4 (the fixed 50 trees; rN = same trees and SNVs, --read-seed 90000+N*1000+seed),
#   tune / hold (120 trees: 20 trunk-only + 25 each of K 2,3,4,5; tune seeds 21001+, hold 22001+)
set -u
export S=$1 X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work; export D=$X/sets/$S
FIX="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one(){ s=$1; W=$D/s$s; [ -s $W/in/pairs.tsv ] && return; mkdir -p $W/work
  C="--coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5"
  case $S in fix) A="--n-clones 3 --n-snv 1000 --seed $s";; r*) A="--n-clones 3 --n-snv 1000 --seed $s --read-seed $(( 90000 + ${S#r} * 1000 + s ))";;
    tune|hold*) o=$(( (s - 1) % 1000 )); if [ $o -lt 20 ]; then echo "clone T root 1.0 1000" > $W/work/d.tsv; A="--design $W/work/d.tsv --seed $s"; else A="--n-clones $(( (o - 20) / 25 + 2 )) --n-snv 1000 --seed $s"; fi;; esac
  $X/bin/diplosim_rs $A $C --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "FAIL $S $s"; }
export -f one
case $S in tune) L=$(seq 21001 21120);; hold) L=$(seq 22001 22120);; *) L=$FIX;; esac
echo $L | tr ' ' '\n' | xargs -P 30 -I{} bash -c 'one {}'; echo "done $S $(ls -d $D/s*/in/pairs.tsv | wc -l)"
