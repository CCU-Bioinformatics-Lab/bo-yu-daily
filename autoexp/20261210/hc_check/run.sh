#!/bin/bash
# haploclone small-data check: does each bulk noise model make pre-clustering split the trunk?
# usage: run.sh <config_name> "<diplosim extra args>"   (10 trees, 3 clones, 1000 SNVs, coverage 60)
D=/bip8_disk/boyu114/autoexp_20261210_data; W=$D/hc_check/$1; mkdir -p $W/sim $W/in $W/out
CONV=/bip8_disk/boyu114/main_work/autoexp/20261209/diplosim_to_haploclone_cnmode.py
for s in $(seq 1 10); do
  $D/bin/diplosim_nb --n-clones 3 --n-snv 1000 --prop-truncal-snvs 0.6 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1 --seed $((s+500)) --out $W/sim/s$s $2 > /dev/null 2>&1
  CN_MODE=ceil python3 $CONV $W/sim/s$s $W/in/in$s > /dev/null 2>&1
done
THREADS=4 PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261209/pre.sh $D/bin/haploclone_base $W/in $W/out 1 10 > /dev/null
echo done $1
