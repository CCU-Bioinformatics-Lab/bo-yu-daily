#!/bin/bash
# Pair coverage of merged clone pairs (2026-12-12, after the run). Regenerates the baseline grid of run_base.sh
# (seed groups 1000/1100/1200 x 100/40x x purity 0.7/0.9; same diplosim 0260625 flags), keeps pairs.tsv, clusters with Q8.
set -u
D=/bip8_disk/boyu114/pairs_cov_20261212_data; C=/bip8_disk/boyu114/main_work/autoexp/20261212
CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py; B=$D/bin/diplosim_main
export D C CONV B OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
one() {
  cov=$1; p=$2; off=$3; s=$4; i=$((s-off)); if [ $i -le 10 ]; then n=3; else n=5; fi; q=0.$(( s*7919%81 + 10 ))
  W=$D/grid/e_c${cov}_p${p}_o$off; I=$W/in$s; mkdir -p $W/sim $D/designs
  if [ ! -s $I/data_hp.tsv ]; then
    [ -s $D/designs/R_$s.tsv ] || python3 $C/gen_design.py $s $n $D/designs/R_$s.tsv
    $B --design $D/designs/R_$s.tsv --coverage $cov --prop-snv-before-gain $q --cn-contiguous --constant-multiplicity false --read-length 20000 --snvs-per-mb 5 --min-tumour-purity $p --max-tumour-purity $p --seed $s --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $W $s"; return; }
    python3 $CONV $W/sim/s$s $W/raw$s > /dev/null 2>&1 || { echo "conv fail $W $s"; return; }
    mkdir -p $I; cp $W/raw$s/truth.tsv $W/raw$s/truth_tree.tsv $W/raw$s/pairs.tsv $I/
    for f in data.tsv data_hp.tsv; do awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="alt_counts") c=i; print; next} $c>0' $W/raw$s/$f > $I/$f; done
    rm -rf $W/sim/s$s $W/raw$s
  fi
  [ -s $I/Q8.tsv ] || QUOTA=1 python3 $C/mclust8q.py $I/data_hp.tsv $I/Q8.tsv > $I/Q8.log 2>&1
}
export -f one
for off in 1000 1100 1200; do for cov in 100 40; do for p in 0.7 0.9; do for i in $(seq 1 20); do echo $cov $p $off $((off+i)); done; done; done; done | xargs -P 40 -n 4 bash -c 'one "$@"' _
echo done
