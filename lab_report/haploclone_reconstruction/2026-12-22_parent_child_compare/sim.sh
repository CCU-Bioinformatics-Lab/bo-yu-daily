#!/bin/bash
# Step 3 simulation, 2 x 2 redraw: CCFs of tree 4 or tree 28 x SNV numbers of tree 4 or tree 28; 50 new seeds per cell, SNV positions and reads redrawn; parameters of ../2026-12-20_joint_fresh50/run.sh. usage: bash sim.sh
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work D=/bip8_disk/boyu114/autoexp_runs/data/parent_child_compare_20261222; ulimit -v 8000000
sim(){ cell=$1; s=$2; W=$D/$cell/s$s; mkdir -p $W/work $W/tree; [ -s $W/work/a1.tsv ] && return
  case $cell in ccf4_*) p=0.4699 c=0.3787;; *) p=0.573 c=0.4926;; esac; case $cell in *_n4) np=91 nc=409;; *) np=484 nc=16;; esac
  printf "clone T root 1.0 500\nclone A T $p $np\nclone B A $c $nc\n" > $W/work/d.tsv
  $X/bin/diplosim_rs --design $W/work/d.tsv --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out $W/work/sim > $W/work/sim.log 2>&1 &&
    python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > $W/work/conv.log 2>&1 || { echo "SIMFAIL $cell $s"; return; }
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv; }
export -f sim; i=0; for cell in ccf4_n4 ccf28_n28 ccf4_n28 ccf28_n4; do for s in $(seq $((700001+i*1000)) $((700050+i*1000))); do echo $cell $s; done; i=$((i+1)); done | xargs -P 40 -n 2 bash -c 'sim "$@"' _
ls $D/ccf*/s*/work/a1.tsv | wc -l
