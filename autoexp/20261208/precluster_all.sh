#!/bin/bash
# usage: precluster_all.sh OUT_DIR IN_DIR SEEDS... (extra flags via FLAGS env)
D=$1; IN=$2; shift 2; mkdir -p $D
for s in "$@"; do echo $s; done | xargs -P ${PAR:-20} -I{} bash -c 'echo "{} $(python3 -I autoexp/20261208/hp_precluster.py '"$FLAGS"' '"$IN"'/in{}/data_hp.tsv '"$D"'/clusters_s{}.tsv 2>&1)" >> '"$D"'/precluster.txt'
