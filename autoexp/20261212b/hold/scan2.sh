#!/bin/bash
# Holdout: simulate seeds 101.. with the c100d25 settings (CONIPHER random tree, no CCF limits); list shape per seed.
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work
for s in $(seq 201 420); do
  W=$N/hold2/c100d25/s$s; mkdir -p $W
  $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 100000 --snvs-per-mb 25 --seed $s --out $W/sim > $W/sim.log 2>&1 || { echo -e "$s\tfail"; continue; }
  python3 $R/tools/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1
  awk -F'\t' 'NR>1 && $2!="root"{p[$2]++} END{sh="linear"; for(k in p) if(p[k]>1) sh="branch"; print sh}' $W/in/truth_tree.tsv | sed "s/^/$s\t/"
done
