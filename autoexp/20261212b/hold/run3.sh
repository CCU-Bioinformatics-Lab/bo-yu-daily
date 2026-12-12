#!/bin/bash
# Holdout 3 (fresh, dense c100d25 settings; pre-registered for M8 before any result): seeds 401.. first 50 linear + 50 branching.
# Arms: hpp (seeds 1 4 5), pa (M4 on hpp h1 precluster) seeds 1 4 5, ours, m8 (ours clusters -> M4 -> haploclone) seeds 1 4 5.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
for s in $(seq 401 700); do
  W=$N/hold3/s$s; mkdir -p $W/pa $W/m8
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 100000 --snvs-per-mb 25 --seed $s --out $W/sim > $W/sim.log 2>&1 && python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1; } || { echo -e "$s\tfail"; continue; }
  awk -F'\t' 'NR>1 && $2!="root"{p[$2]++} END{sh="linear"; for(k in p) if(p[k]>1) sh="branch"; print sh}' $W/in/truth_tree.tsv | sed "s/^/$s\t/"
done > $R/hold/shapes3.txt
awk '$2=="linear"' $R/hold/shapes3.txt | head -50 | cut -f1 | tr '\n' ' ' > $R/hold/lin3.txt
awk '$2=="branch"' $R/hold/shapes3.txt | head -50 | cut -f1 | tr '\n' ' ' > $R/hold/br3.txt
HS="$(cat $R/hold/lin3.txt $R/hold/br3.txt)"
hc() { W=$1; arm=$2; h=$3; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""
  if [ $arm = pa ]; then until [ -s $W/hpp/h1/run.precluster.tsv ]; do sleep 5; done
    [ -s $W/pa/clusters.tsv ] || python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/pa/clusters.tsv > $W/pa/pa.log 2>&1; X="-c $W/pa/clusters.tsv"; fi
  if [ $arm = m8 ]; then until [ -s $W/ours/clusters.tsv ]; do sleep 5; done
    [ -s $W/m8/clusters.tsv ] || python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/ours/clusters.tsv $W/m8/clusters.tsv > $W/m8/pa.log 2>&1; X="-c $W/m8/clusters.tsv"; fi
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
ours() { W=$1; [ -s $W/ours/x_map.nwk ] || python3 -W ignore $R/restart/ours.py $W/in $W/ours --soft --ksel joint --pi-iters 5 > $W/ours.log 2>&1; }
export -f hc ours; export N B R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in $HS; do echo $N/hold3/s$s; done | xargs -P 25 -I{} bash -c 'ours {}'
for s in $HS; do echo $N/hold3/s$s hpp 1; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
for s in $HS; do for a in pa m8; do for h in 1 4 5; do echo $N/hold3/s$s $a $h; done; done; for h in 4 5; do echo $N/hold3/s$s hpp $h; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
echo done
