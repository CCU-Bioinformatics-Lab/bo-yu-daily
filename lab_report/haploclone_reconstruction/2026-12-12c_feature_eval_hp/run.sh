#!/bin/bash
# Feature check 1: HP (2026-12-12). diplosim main 0260625 fixed params (3 clones, 1000 SNV, purity 1.0, 40x, no CN, no noise),
# seeds 1..N; haploclone main a4fb55f, one chain seed; arms: nohp (base, data.tsv), hp (base, data_hp.tsv = HP pre-clustering,
# the default HP pipeline), hp_a1 (A1 emission, data_hp.tsv). usage: bash run.sh N
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
export D B R OMP_NUM_THREADS=1
one() {
  s=$1; arm=$2; W=$D/hp/s$s; mkdir -p $W
  [ -s $W/in/data_hp.tsv ] || { $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --seed $s --out $W/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null; }
  case $arm in nohp) m=base; f=data.tsv;; hp) m=base; f=data_hp.tsv;; hp_a1) m=a1; f=data_hp.tsv;; esac
  [ -s $W/${arm}_map.tsv ] && return
  $B/haploclone_main --hp-mode $m run -i $W/in/$f -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B/haploclone_main --hp-mode $m map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1
}
export -f one
N=${1:-50}
# simulate first (serial per seed inside one), then all arms in parallel
for s in $(seq 1 $N); do echo $s hp; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
for s in $(seq 1 $N); do for a in nohp hp_a1; do echo $s $a; done; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
echo done
