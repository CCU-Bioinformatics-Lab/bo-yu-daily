#!/bin/bash
# Information limit of HP pre-clustering vs CCF gap between two clones (2026-12-15, user: 「資訊上限做一頁示意圖表示證據：
# 兩相近 clone 的 CCF 如果小於一個值，就幾乎會合併」). diplosim --design: trunk CCF 1.0 (500 SNV) -> A CCF 0.6 -> B CCF 0.6 - gap
# (linear, parent-child); B has N SNVs (250 = equal halves, or 25 = small clone), A the rest (total 1000). 1+1, purity 1, 40x,
# no pairs. haploclone exp/precluster-ktest default pre-clustering (alpha 0.05, 40 bootstraps); only the pre-cluster file is used
# (MCMC run with 1 iteration). 20 seeds per (gap, N).
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; O=$D/ccfgap_20261215; R=/bip8_disk/boyu114/main_work
GAPS="0.02 0.04 0.06 0.08 0.10 0.12 0.15 0.20 0.25 0.30"
one() { n=$1; g=$2; s=$3; W=$O/n$n/g$g/s$s; mkdir -p $W; [ -s $W/run.precluster.tsv ] && return
  b=$(python3 -c "print(f'{0.6-$g:.3f}')"); a=$((500-n))
  printf 'clone T root 1.0 500\nclone A T 0.6 %d\nclone B A %s %d\n' $a $b $n > $W/design.tsv
  $D/bin/diplosim_main --design $W/design.tsv --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --seed $s --out $W/sim > $W/sim.log 2>&1 &&
  python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null &&
  OMP_NUM_THREADS=1 $D/bin/haploclone_ktest --hp-mode base run -i $W/in/data_hp.tsv -o $W/run -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/run.log 2>&1; }
export -f one; export D O R
for n in 250 25; do for g in $GAPS; do for s in $(seq 1 20); do echo $n $g $s; done; done; done | xargs -P 60 -n 3 bash -c 'one "$@"' _
echo done
