#!/bin/bash
# Baseline arms on one set. usage: bash arms.sh <set>   writes W/k_<arm>.txt (one number: inferred clone count)
#   hpr2 = HP clustering + frozen pair rule on alt >= 2 (the 46/50 method); hpr1 = same on alt >= 1; sc4 = joint VAF + pair likelihood (alt >= 1)
set -u
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; export D=$X/sets/$1
flt(){ awk -F'\t' -v t=$3 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=t' $1 > $2; }
one(){ W=$D/s$1; a=$2
  [ -s $W/k_$a.txt ] && return
  case $a in hpr*) t=${a#hpr}; flt $W/in/data_hp.tsv $W/work/a$t.tsv $t
      $X/bin/haploclone_minalt --hp-mode base run -i $W/work/a$t.tsv -o $W/work/run_$a --precluster-min-alt $t -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/work/$a.log 2>&1
      python3 $R/lab_report/haploclone_reconstruction/2026-12-17_bayes_k/pair_rule.py $W/in $W/work/a$t.tsv $W/work/run_$a.precluster.tsv > $W/work/$a.k && cut -d' ' -f1 $W/work/$a.k > $W/k_hp$t.txt && cut -d' ' -f2 $W/work/$a.k > $W/k_$a.txt;;
    sc4) V=$W/work/sc4; mkdir -p $V/in; flt $W/in/data_hp.tsv $V/in/data_hp.tsv 1; ln -sfn $W/in/pairs.tsv $V/in/pairs.tsv
      python3 $R/autoexp/20261213b/sc4/sc4.py $V 0 > $W/work/sc4.log 2>&1 && tail -n +2 $V/sc4_map.tsv | cut -f2 | sort -u | wc -l > $W/k_sc4.txt;; esac
  [ -s $W/k_$a.txt ] || echo "FAIL $1 $a"; }
export -f one flt
for a in hpr2 hpr1 sc4; do for W in $D/s*; do echo ${W##*/s} $a; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo "done $1"
