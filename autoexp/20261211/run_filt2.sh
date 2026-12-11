#!/bin/bash
# PROTOCOL addendum 10:38: drop SNVs with 0 tumour alt reads (a caller would never report them; diplosim keeps
# mutations removed by losses with TRUE_CCF 0) from every method's input. Reuses the simulations of <src_cfg_dir>.
# usage: run_filt.sh <src_cfg_dir> <dst_cfg_dir> <seed_off> [features, default "F0 F1 F1m2"]
set -u
SRC=$1; W=$2; OFF=$3; FEATS=${4:-F0 F1 F1m2}
D=/bip8_disk/boyu114/autoexp_20261211_data; H=$D/bin/haploclone_base; PV=$D/venv_pyclone/bin/pyclone-vi; M=/bip8_disk/boyu114/main_work/autoexp/20261211/mclust2.py
export SRC W OFF FEATS H PV M HXF NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() {
  s=$1; S=$SRC/in/in$s; I=$W/in/in$s; [ -s $S/data_hp.tsv ] || return
  mkdir -p $I; cp $S/truth.tsv $S/truth_tree.tsv $I/
  for f in data.tsv data_hp.tsv; do awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="alt_counts") c=i; print; next} $c>0' $S/$f > $I/$f; done
  for F in $FEATS; do
    R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C
    case $F in
      F0) $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d beta-binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
          $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
          cut -f1-3 $R/pv_s$s.tsv > $C/clusters_s$s.tsv
          RAYON_NUM_THREADS=1 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1 ;;
      F1) RAYON_NUM_THREADS=1 $H run -i $I/data_hp.tsv ${HXF:-} -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
          cp $R/r_s$s.precluster.tsv $C/clusters_s$s.tsv ;;
      F1m2) python3 $M $I/data_hp.tsv $C/clusters_s$s.tsv > $R/m_s$s.log 2>&1
          RAYON_NUM_THREADS=1 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1 ;;
    esac
    $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-20} -I{} bash -c 'one {}'
for F in $FEATS; do python3 /bip8_disk/boyu114/main_work/autoexp/20261211/eval_grid.py $W $F $OFF > $W/$F/score.tsv; done
echo "done $W"
