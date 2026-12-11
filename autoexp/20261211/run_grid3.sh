#!/bin/bash
# autoexp 20261211 grid runner v2 (second line): diplosim cn-pairs binary (+ --hp-rho, pairs with CN), convert2.py (CN segments).
# usage: run_grid2.sh <cfg> <seed_off> "<diplosim flags>" [features, default "F0 F1 F2"] [HX extra haploclone flags for HP groups]
# Same seeds/tree layout as run_grid.sh. F2 = F1 + --pairs/--segments/--hp-data (C4, --pair-pool default on).
set -u
CFG=$1; OFF=$2; SIMF=$3; FEATS=${4:-F0 F1 F2}; HX=${5:-}
D=/bip8_disk/boyu114/autoexp_20261211_data; W=$D/grid2/$CFG; mkdir -p $W/sim $W/in
B=${DSIM:-$D/bin/diplosim_cnpairs}; H=$D/bin/haploclone_base; PV=$D/venv_pyclone/bin/pyclone-vi; CONV=/bip8_disk/boyu114/main_work/autoexp/20261211/convert2.py
export B H PV W SIMF HX CONV OFF FEATS NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
one() {
  s=$1; i=$((s-OFF)); if [ $i -le 10 ]; then n=3; else n=5; fi; q=0.$(( s*7919%81 + 10 ))
  if [ ! -s $W/in/in$s/data_hp.tsv ]; then
    $B --n-clones $n --n-snv 1000 --prop-truncal-snvs 0.6 --coverage 40 --prop-snv-before-gain $q $SIMF \
       --seed $s --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $s"; return; }
    python3 $CONV $W/sim/s$s $W/in/in$s > /dev/null 2>&1 || { echo "conv fail $s"; return; }
  fi
  I=$W/in/in$s
  for F in $FEATS; do
    R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C
    case $F in
      F0) $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d beta-binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
          $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
          cut -f1-3 $R/pv_s$s.tsv > $C/clusters_s$s.tsv
          RAYON_NUM_THREADS=2 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1 ;;
      F1|F1i|F2) X=""; [ $F = F1i ] && X="--precluster-ignore-cn"
          [ $F = F2 ] && X="--pairs $I/pairs.tsv --segments $I/segments.tsv --hp-data $I/data_hp.tsv"
          RAYON_NUM_THREADS=2 $H run -i $I/data_hp.tsv $X $HX -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
          cp $R/r_s$s.precluster.tsv $C/clusters_s$s.tsv ;;
    esac
    MX=""; [ $F = F2 ] && MX="--pairs $I/pairs.tsv --segments $I/segments.tsv --hp-data $I/data_hp.tsv"
    $H map -i $R/r_s$s $MX -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-15} -I{} bash -c 'one {}'
for F in $FEATS; do python3 /bip8_disk/boyu114/main_work/autoexp/20261211/eval_grid.py $W $F $OFF > $W/$F/score.tsv; done
echo "done $CFG"
