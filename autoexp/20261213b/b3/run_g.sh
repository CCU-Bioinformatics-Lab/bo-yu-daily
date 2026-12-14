#!/bin/bash
# B3 extra arm SC7g: SC7 with SC7_E = what a germline het-SNP measurement would see on these simulations = own-HP ref share of
# a fully-carried SNV = alt->ref + HP mis-tag (0.002): ont 0.028, pb 0.006 (eps unchanged: 0.026 / 0.004). Same inputs as run.sh
# (in/ and baseline maps symlinked). usage: bash run_g.sh  -> /bip8_disk/boyu114/autoexp_20261213b_data/b3/<set>_g/s<seed>/sc7_map.*
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data/b3; X=/bip8_disk/boyu114/main_work/autoexp/20261213b
one() { S=$1; s=$2; case $S in ont) E=0.028; e=0.026;; pb) E=0.006; e=0.004;; esac
  W=$D/${S}_g/s$s; mkdir -p $W/work; [ -e $W/in ] || ln -s $D/$S/s$s/in $W/in
  for h in 1 4 5; do for x in tsv nwk; do [ -e $W/base_h${h}_map.$x ] || ln -s $D/$S/s$s/base_h${h}_map.$x $W/base_h${h}_map.$x; done; done
  [ -s $W/sc7_map.nwk ] || SC7_E=$E OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 $X/r3/sc7_na.py $W $e > $W/work/sc7.log 2>&1; }
export -f one; export D X
for S in pb ont; do for s in $(seq 3001 3120); do echo "$S $s"; done; done | xargs -P 25 -n 2 bash -c 'one $0 $1'
echo done
