#!/bin/bash
# Tree 28 type (parent 0.573 with 484 SNVs, child 0.4926 with 16), no read errors: longer reads or more depth. Seeds 701001-701050, the seeds of cell ccf28_n28 in ../2026-12-22_parent_child_compare. usage: bash sim_more.sh
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work D=/bip8_disk/boyu114/autoexp_runs/data/no_pair_features_20261222; ulimit -v 8000000
sim(){ cell=$1; s=$2; W=$D/$cell/s$s; mkdir -p $W/work $W/tree; [ -s $W/work/a1.tsv ] && return; case $cell in read100kb) L=100000 C=40;; depth120) L=20000 C=120;; esac
  printf "clone T root 1.0 500\nclone A T 0.573 484\nclone B A 0.4926 16\n" > $W/work/d.tsv
  $X/bin/diplosim_rs --design $W/work/d.tsv --seed $s --coverage $C --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $L --snvs-per-mb 5 --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 &&
    python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1 || { echo "SIMFAIL $cell $s"; return; }
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv; }
export -f sim; for c in read100kb depth120; do for s in $(seq 701001 701050); do echo $c $s; done; done | xargs -P 30 -n 2 bash -c 'sim "$@"' _; ls $D/*/s*/work/a1.tsv | wc -l
