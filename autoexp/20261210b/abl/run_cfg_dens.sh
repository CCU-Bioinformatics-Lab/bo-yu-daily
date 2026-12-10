#!/bin/bash
# Ablation runner (autoexp 20261210b). usage: run_cfg.sh <cfg_name> <seed_offset> "<diplosim noise flags>" ["<haploclone extra flags>"]
# 4 cells: N3/depth40 seeds O+1..O+20, N3/depth60 O+21..O+40, N5/depth40 O+41..O+60, N5/depth60 O+61..O+80.
# Base (every cfg): --snvs-per-mb ${DENS:-30} --read-length 15000 so read pairs exist; noise flags are added on top.
set -u
NAME=$1; OFF=$2; NOISE=$3; HX=${4:-}
D=/bip8_disk/boyu114/autoexp_20261210b_data; W=$D/abl/$NAME; mkdir -p $W/sim $W/in $W/clusters $W/run
B=$D/bin/diplosim_full; H=$D/bin/haploclone_base; CONV=/bip8_disk/boyu114/main_work/autoexp/20261210b/abl/convert.py
PUR=${PUR:-1}; export B H W NOISE HX CONV OFF PUR
one() {
  s=$1; i=$((s-OFF)); if [ $i -le 40 ]; then n=3; else n=5; fi; c=$(( ((i-1)/20)%2==0 ? 40 : 60 ))
  $B --n-clones $n --n-snv 1000 --prop-truncal-snvs 0.6 --coverage $c --min-tumour-purity $PUR --max-tumour-purity $PUR \
     --snvs-per-mb ${DENS:-30} --read-length 15000 --seed $s $NOISE --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $s"; return; }
  CN_MODE=ceil python3 $CONV $W/sim/s$s $W/in/in$s > /dev/null 2>&1 || { echo "conv fail $s"; return; }
  I=$W/in/in$s; P=""; [ -s $I/pairs.tsv ] && [ "$HX" != NOPAIRS ] && P="--pairs $I/pairs.tsv --segments $I/segments.tsv --hp-data $I/data_hp.tsv"
  RAYON_NUM_THREADS=2 $H run -i $I/data_hp.tsv $P ${HX/NOPAIRS/} -o $W/run/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run/r_s$s.log 2>&1
  $H map -i $W/run/r_s$s -o $W/run/r_s${s}_map.tsv -t $W/run/r_s${s}_map.nwk >> $W/run/r_s$s.log 2>&1
  ln -sf ../run/r_s$s.precluster.tsv $W/clusters/clusters_s$s.tsv
}
export -f one
seq $((OFF+1)) $((OFF+80)) | xargs -P ${PAR:-16} -I{} bash -c 'one {}'
python3 /bip8_disk/boyu114/main_work/autoexp/20261210b/abl/eval_ablation.py $W $OFF > $W/score.tsv && echo "done $NAME"
