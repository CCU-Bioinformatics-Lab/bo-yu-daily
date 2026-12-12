#!/bin/bash
# usage: runall.sh <feature> [opts...]  runs ccfmix on 80 units, scores
F=$1; shift; B=/bip8_disk/boyu114/autoexp_20261212_data; export OMP_NUM_THREADS=1
for c in e_c100_p0.7_o1000 e_c100_p0.9_o1000 e_c40_p0.7_o1000 e_c40_p0.9_o1000; do
  W=$B/restart/$c; mkdir -p $W/$F/clusters; [ -e $W/in ] || ln -s $B/grid/$c/in $W/in
  for s in $(seq 1001 1020); do echo "python3 $B/restart/code/ccfmix.py $W/in/in$s $W/$F/clusters/clusters_s$s.tsv $* 2> $W/$F/clusters/log_s$s.txt"; done
done | xargs -P 20 -I{} bash -c "{}"
for c in e_c100_p0.7_o1000 e_c100_p0.9_o1000 e_c40_p0.7_o1000 e_c40_p0.9_o1000; do python3 /bip8_disk/boyu114/main_work/autoexp/20261212/score_cl.py $B/restart/$c $F > $B/restart/$c/$F/score.tsv; tail -1 $B/restart/$c/$F/score.tsv; done
