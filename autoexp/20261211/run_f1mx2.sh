#!/bin/bash
# F1m (exploration): mclust.py pre-clustering (multiplicity summed, shared m prior) -> haploclone base -c on data.tsv.
# usage: run_f1m.sh <cfg_dir> <seed_off>
set -u
W=$1; OFF=$2; H=/bip8_disk/boyu114/autoexp_20261211_data/bin/haploclone_base; M=/bip8_disk/boyu114/main_work/autoexp/20261211/${MC:-mclust.py}
export W OFF H M FN OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() {
  s=$1; I=$W/in/in$s; [ -s $I/data_hp.tsv ] || return
  R=$W/${FN:-F1m}/run; C=$W/${FN:-F1m}/clusters; mkdir -p $R $C
  python3 $M $I/data_hp.tsv $C/clusters_s$s.tsv > $R/m_s$s.log 2>&1 || return
  RAYON_NUM_THREADS=1 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
  $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-15} -I{} bash -c 'one {}'
python3 /bip8_disk/boyu114/main_work/autoexp/20261211/eval_grid.py $W ${FN:-F1m} $OFF > $W/${FN:-F1m}/score.tsv
echo "done $W ${FN:-F1m}"
