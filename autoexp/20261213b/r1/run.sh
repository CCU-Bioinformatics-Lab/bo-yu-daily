#!/bin/bash
# R1 (S1 side finding): baseline hpp on the same 50 tuning seeds at read length 20/36/111 kb, 5.3 SNV/Mb (HG008-like), diplosim main d3e4d2c,
# haploclone main 4f85f67 seeds 1/4/5. Output $D/r1/L<kb>/s<s>/{in,base_h<h>_map.*}; trace dirs stay in work/ (delete later). usage: bash run.sh
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim() { L=$1; s=$2; W=$D/r1/L$L/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length ${L}000 --snvs-per-mb 5.3 --seed $s --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
run() { L=$1; s=$2; h=$3; W=$D/r1/L$L/s$s
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
export -f sim run; export D B R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for L in 20 36 111; do for s in $SEEDS; do echo "$L $s"; done; done | xargs -P 25 -n 2 bash -c 'sim $0 $1'
for L in 20 36 111; do for h in 1 4 5; do for s in $SEEDS; do echo "$L $s $h"; done; done; done | xargs -P 25 -n 3 bash -c 'run $0 $1 $2'
echo done
