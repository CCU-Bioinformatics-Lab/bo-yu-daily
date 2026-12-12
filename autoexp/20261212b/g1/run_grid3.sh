#!/bin/bash
# G2 (2026-12-12b): grid runner with arms hpp, pa (M4), orp; haploclone seeds 1 4 5; skips finished outputs.
# usage: run_grid3.sh <cfg> <read length> <snvs per mb> <coverage> [extra sim flags]
set -u
C=$1; RL=$2; DEN=$3; COV=$4; SX=${5:-}
T=/bip8_disk/boyu114/feature_eval_20261212_data/pairs; N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim() {
  s=$1; W=$N/g1/$C/s$s; mkdir -p $W; [ -s $W/in/pairs.tsv ] && return 0
  python3 $R/autoexp/20261212b/mk_design11.py $T/s$s/in $W/design.txt
  for ds in $s 1$s 2$s; do
    $B/diplosim_main --design $W/design.txt --coverage $COV --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $RL --snvs-per-mb $DEN $SX --seed $ds --out $W/sim > $W/sim.log 2>&1 && break
  done
  python3 $R/tools/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1 &&
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv
}
one() {
  s=$1; arm=$2; hs=$3; W=$N/g1/$C/s$s; I=$W/in; O=$W/$arm/h$hs; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--hp-data $I/data_hp.tsv --segments $I/segments.tsv --pairs $I/pairs.tsv"; X=""
  [ $arm = orp ] && X="-c $W/oracle.tsv"
  if [ $arm = pa ]; then
    until [ -s $W/hpp/h1/run.precluster.tsv ]; do sleep 5; done
    python3 $R/autoexp/20261212b/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h1/run.precluster.tsv $O/clusters.tsv > $O/pa.log 2>&1 || return 1
    X="-c $O/clusters.tsv"
  fi
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f sim one; export C RL DEN COV SX T N B R OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'sim {}'
for s in $SEEDS; do for h in 1 4 5; do echo $s hpp $h; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
for s in $SEEDS; do for a in pa orp; do for h in 1 4 5; do echo $s $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
echo done
