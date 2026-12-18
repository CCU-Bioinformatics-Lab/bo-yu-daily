#!/bin/bash
# Ablation: the adopted joint model (SC4) without read pairs (one all-zero pair row, as autoexp 20261215 vonly). usage: bash nopair.sh <set...>  -> W/k_sc4np.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one(){ W=$1; V=$W/work/sc4np; mkdir -p $V/in; cp $W/work/sc4/in/data_hp.tsv $V/in/
  { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==FNR{k[$1]=1;next} ($1 in k)&&($2 in k){printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3;exit}' $V/in/data_hp.tsv $W/in/pairs.tsv; } > $V/in/pairs.tsv
  python3 /bip8_disk/boyu114/main_work/autoexp/20261213b/sc4/sc4.py $V 0 > $V/log 2>&1 && tail -n +2 $V/sc4_map.tsv | cut -f2 | sort -u | wc -l > $W/k_sc4np.txt || echo FAIL $W; }
export -f one; for s in "$@"; do ls -d /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; done | xargs -P 45 -I{} bash -c 'one {}'; echo done
