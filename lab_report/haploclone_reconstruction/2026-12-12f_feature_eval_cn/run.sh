#!/bin/bash
# Feature check 3 (2026-12-12): HP and read pairs again, now with copy-number regions. Same 50 trees (designs from the 1+1
# truth: topology, CCF, SNVs per clone) + truncal CN events (CONIPHER proportions: gained 0.5, lost 0.3), --cn-contiguous,
# read pairs that follow the copies (--pair-copy-reads --pair-copy-tree; no read error). Converter convert4.py (segment states).
# Arms: nohp (base, data.tsv), hp (base, data_hp.tsv: HP pre-clustering), hpp (hp + --pairs).
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; H=/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn
CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; arm=$2; W=$D/cn/s$s; I=$W/in; mkdir -p $W
  if [ ! -s $I/pairs.tsv ]; then
    python3 $H/make_design.py $D/hp/s$s/in $W/design.txt
    $B/diplosim_main --design $W/design.txt --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --cn-contiguous --read-length 20000 --snvs-per-mb 5 --pair-copy-reads --pair-copy-tree --seed $s --out $W/sim > $W/sim.log 2>&1 && python3 $CONV $W/sim $I > $W/conv.log 2>&1
  fi
  [ -s $W/${arm}_map.nwk ] && return
  case $arm in nohp) M=base; F=data.tsv; P="";; hp) M=base; F=data_hp.tsv; P="";; hpp) M=base; F=data_hp.tsv; P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv";; esac
  $B/haploclone_main --hp-mode $M $P run -i $I/$F -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B/haploclone_main --hp-mode $M $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1
}
export -f one; export D B H CONV OMP_NUM_THREADS=1
for s in $SEEDS; do echo $s hp; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
for s in $SEEDS; do echo $s hpp; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
echo fast_done
for s in $SEEDS; do echo $s nohp; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
echo done
