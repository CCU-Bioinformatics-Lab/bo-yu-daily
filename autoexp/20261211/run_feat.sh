#!/bin/bash
# Extra HP feature group on an existing grid config. usage: run_feat.sh <cfg_dir> <seed_off> <feat_name> "<transform cmd or ->" "<haploclone extra flags>"
# transform: called as `<cmd> IN_TSV OUT_TSV` on in/in<s>/data_hp.tsv; "-" = none.
set -u
W=$1; OFF=$2; F=$3; TR=$4; HX=$5
H=/bip8_disk/boyu114/autoexp_20261211_data/bin/haploclone_base
export W OFF F TR HX H
one() {
  s=$1; I=$W/in/in$s; [ -s $I/data_hp.tsv ] || return
  R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C
  IN=$I/data_hp.tsv; if [ "$TR" != "-" ]; then IN=$R/data_hp_s$s.tsv; $TR $I/data_hp.tsv $IN > /dev/null; fi
  RAYON_NUM_THREADS=2 $H run -i $IN $HX -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
  cp $R/r_s$s.precluster.tsv $C/clusters_s$s.tsv
  $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-10} -I{} bash -c 'one {}'
python3 /bip8_disk/boyu114/main_work/autoexp/20261211/eval_grid.py $W $F $OFF > $W/$F/score.tsv
echo "done $W $F"
