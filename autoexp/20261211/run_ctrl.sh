#!/bin/bash
# verify_1 controls on gridF cfg dir: F0b = PyClone-VI -d binomial; F0m2 = mclust2 on total reads only (nohp.py). usage: run_ctrl.sh <cfg_dir> <off>
set -u
W=$1; OFF=$2; D=/bip8_disk/boyu114/autoexp_20261211_data; H=$D/bin/haploclone_base; PV=$D/venv_pyclone/bin/pyclone-vi; A=/bip8_disk/boyu114/main_work/autoexp/20261211
export W OFF H PV A NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() {
  s=$1; I=$W/in/in$s; [ -s $I/data_hp.tsv ] || return
  for F in F0b F0m2; do
    R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C
    if [ $F = F0b ]; then
      $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
      $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
      cut -f1-3 $R/pv_s$s.tsv > $C/clusters_s$s.tsv
    else
      python3 $A/nohp.py $I/data_hp.tsv $R/nohp_s$s.tsv && python3 $A/mclust2.py $R/nohp_s$s.tsv $C/clusters_s$s.tsv > $R/m_s$s.log 2>&1
    fi
    RAYON_NUM_THREADS=1 $H run -i $I/data.tsv -c $C/clusters_s$s.tsv -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
    $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-20} -I{} bash -c 'one {}'
for F in F0b F0m2; do python3 $A/eval_grid.py $W $F $OFF > $W/$F/score.tsv; done
echo "done $W"
