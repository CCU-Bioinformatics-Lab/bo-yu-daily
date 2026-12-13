#!/bin/bash
# EDA pilot: 20 trees (3 clones, 1+1, 1000 SNV, purity 1, 40x, 20 kb, 5/Mb), clean vs --noise-profile ont; haploclone hpp seed 1, with and without -l 0.01.
set -u
N=/bip8_disk/boyu114/autoexp_20261213_data; B=$N/bin; T=/bip8_disk/boyu114/main_work/tools
sim() { s=$1; nz=$2; W=$N/pilot/$nz/s$s; [ -s $W/in/pairs.tsv ] && return 0; mkdir -p $W
  X=""; [ $nz = ont ] && X="--noise-profile ont"
  $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --read-length 20000 --snvs-per-mb 5 --seed $s $X --out $W/sim > $W/sim.log 2>&1
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; }
hc() { W=$1; arm=$2; I=$W/in; O=$W/$arm; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""; [ $arm = out ] && X="-l 0.01"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 $X > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f sim hc; export N B T OMP_NUM_THREADS=1
for s in $(seq 1 20); do for z in clean ont; do echo $s $z; done; done | xargs -P 20 -n 2 bash -c 'sim "$@"' _
for s in $(seq 1 20); do for z in clean ont; do for a in hpp out; do echo $N/pilot/$z/s$s $a; done; done; done | xargs -P 20 -n 2 bash -c 'hc "$@"' _
echo done
