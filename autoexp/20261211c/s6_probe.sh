#!/bin/bash
# Surprise 6 probe: fully phased E3 c100 p0.7 holdout trees (u0 tables from run_unph.sh) clustered with mclust8s NST=100;
# one-to-one vs NST=20 (unph.tsv F=0) and F=0.1. No deletion. Output s6/s6.tsv
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; X=/bip8_disk/boyu114/autoexp_20261211c_data/unph_work; O=/bip8_disk/boyu114/autoexp_20261211c_data/s6
one() { s=$1; c=E3_c100_p0.7_o300; W=/bip8_disk/boyu114/autoexp_20261211c_data/m2/$c
  NST=100 OMP_NUM_THREADS=1 python3 $C/mclust8s.py $X/${c}_$s.u0.tsv $O/c_$s.tsv 2>/dev/null
  echo -e "$s\t$(python3 -c "
import sys; sys.argv=['x']; exec(open('$C/summ.py').read().split('feats = sys.argv')[0]); print(int(one2one('$W/in/in$s','$O/c_$s.tsv')))")"; }
export -f one; export C X O
seq 301 320 | xargs -P 20 -I{} bash -c 'one {}' > $O/s6.tsv
