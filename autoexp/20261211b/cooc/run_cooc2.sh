#!/bin/bash
# FC realism retest (autoexp 20261211b): = run_cooc.sh but pair data from diplosim_pairs2 with --pair-copy-tree --pair-read-error 0.008 (explore_1); cfg suffix d<D>R. FC only (baselines identical: same data.tsv).
# base cfg: cooc_<scen>_p<p>_base_o<off> runs F0b F1 F0m2 F1m2 (data identical for every density, checked by md5 in compare.py);
# FC cfg:   cooc_<scen>_p<p>_d<D>_o<off> runs only the FC feature (cooc.py through run_g.sh's EXTCL hook).
set -u
OFF=$1; SCEN=$2; PUR=$3; DENS=$4; BASE=${5:-1}; FCF=${6:-FC}; FLIP=${7:-0}
G=/bip8_disk/boyu114/main_work/autoexp/20261211b/run_g.sh
X=/bip8_disk/boyu114/main_work/autoexp/20261211b/cooc/cooc.py
export PAR=${PAR:-10} NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
export EXTCL="python3 $X \"\$1\" \"\$2\" --flip $FLIP 2> \"\${2%.tsv}.log\""
flags() { case $1 in
  cn11) echo "" ;;
  cnwgd) echo "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true" ;;
  cnwgdL) echo "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true --post-wgd-loss 0.3" ;;
  subwgd) echo "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true" ;;
esac; }
PAIRF="--read-length 30000 --pair-copy-reads --cn-contiguous --pair-copy-tree --pair-read-error 0.008"; export DSIM=/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_pairs2
for sc in $SCEN; do for p in $PUR; do
  F="$(flags $sc) --min-tumour-purity $p --max-tumour-purity $p"
  [ "$BASE" = 1 ] && bash $G cooc_${sc}_p${p}_base_o$OFF $OFF "$F $PAIRF --snvs-per-mb 25" "F0b F1 F0m2 F1m2"
  for D in $DENS; do bash $G cooc_${sc}_p${p}_d${D}R_o$OFF $OFF "$F $PAIRF --snvs-per-mb $D" "$FCF"; done
done; done
