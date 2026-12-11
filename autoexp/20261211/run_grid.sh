#!/bin/bash
# autoexp 20261211 grid runner. usage: run_grid.sh <cfg> <seed_off> "<diplosim CN/purity flags>" [features, default "F0 F1 F1i"] [HX extra haploclone flags for HP groups]
# seeds off+1..off+10: 3 clones; off+11..off+20: 5 clones. --prop-snv-before-gain per seed in 0.10-0.90.
# Feature groups (PROTOCOL): F0 PyClone-VI on total reads -> haploclone base -c; F1 data_hp precluster (CN-aware); F1i = F1 + --precluster-ignore-cn.
set -u
CFG=$1; OFF=$2; SIMF=$3; FEATS=${4:-F0 F1 F1i}; HX=${5:-}
D=/bip8_disk/boyu114/autoexp_20261211_data; W=$D/grid/$CFG; mkdir -p $W/sim $W/in
B=$D/bin/diplosim_main; H=$D/bin/haploclone_base; PV=$D/venv_pyclone/bin/pyclone-vi; CONV=/bip8_disk/boyu114/main_work/autoexp/20261211/convert.py
export B H PV W SIMF HX CONV OFF FEATS
one() {
  s=$1; i=$((s-OFF)); if [ $i -le 10 ]; then n=3; else n=5; fi; q=0.$(( s*7919%81 + 10 ))
  if [ ! -s $W/in/in$s/data_hp.tsv ]; then
    $B --n-clones $n --n-snv 1000 --prop-truncal-snvs 0.6 --coverage 40 --prop-snv-before-gain $q $SIMF \
       --seed $s --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $s"; return; }
    CN_MODE=ceil python3 $CONV $W/sim/s$s $W/in/in$s > /dev/null 2>&1 || { echo "conv fail $s"; return; }
  fi
  I=$W/in/in$s
  for F in $FEATS; do
    R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C
    case $F in
      F0) $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d beta-binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
          $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
          cut -f1-3 $R/pv_s$s.tsv > $C/clusters_s$s.tsv
          RAYON_NUM_THREADS=2 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1 ;;
      F1|F1i) X=""; [ $F = F1i ] && X="--precluster-ignore-cn"
          RAYON_NUM_THREADS=2 $H run -i $I/data_hp.tsv $X $HX -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
          cp $R/r_s$s.precluster.tsv $C/clusters_s$s.tsv ;;
    esac
    $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-10} -I{} bash -c 'one {}'
for F in $FEATS; do python3 /bip8_disk/boyu114/main_work/autoexp/20261211/eval_grid.py $W $F $OFF > $W/$F/score.tsv; done
echo "done $CFG"
