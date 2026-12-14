#!/bin/bash
# Holdout 2 (c100d25 settings, 50 linear + 50 branching from seeds 201..): arms hpp and pa, haploclone seeds 1-3.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
SEEDS="$(cat $R/hold/lin2.txt) $(cat $R/hold/br2.txt)"
one() {
  s=$1; arm=$2; hs=$3; W=$N/hold2/c100d25/s$s; I=$W/in; O=$W/$arm/h$hs; mkdir -p $O
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  if [ $arm = hpp ]; then
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  else
    python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h$hs/run.precluster.tsv $O/clusters.tsv > $O/pa.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  fi && $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f one; export N B R OMP_NUM_THREADS=1
for s in $SEEDS; do for h in 1 2 3; do echo $s hpp $h; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
for s in $SEEDS; do for h in 1 2 3; do echo $s pa $h; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
echo done
