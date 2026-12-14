#!/bin/bash
# G1 (2026-12-12b, second line): read length x SNV density grid on the 50 tuning trees, re-simulated from their truth via --design (1+1).
# usage: run_grid.sh <cfg name> <read length> <snvs per mb> <coverage>
# Arms x haploclone seeds 1-3: hp (HP pre-clustering, no pairs), hpp (+pairs), orp (true clusters + pairs).
set -u
C=$1; RL=$2; DEN=$3; COV=$4; SX=${5:-}
T=/bip8_disk/boyu114/feature_eval_20261212_data/pairs; N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim() {
  s=$1; W=$N/g1/$C/s$s; mkdir -p $W
  python3 $R/autoexp/20261212b/mk_design11.py $T/s$s/in $W/design.txt &&
  $B/diplosim_main --design $W/design.txt --coverage $COV --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $RL --snvs-per-mb $DEN $SX --seed $s --out $W/sim > $W/sim.log 2>&1 &&
  python3 $R/tools/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1 &&
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv
}
one() {
  s=$1; arm=$2; hs=$3; W=$N/g1/$C/s$s; I=$W/in; O=$W/$arm/h$hs; mkdir -p $O
  P="--hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""
  [ $arm != hp ] && P="$P --pairs $I/pairs.tsv"; [ $arm = orp ] && X="-c $W/oracle.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f sim one; export C RL DEN COV SX T N B R OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 50 -I{} bash -c 'sim {}'
for s in $SEEDS; do for a in hp hpp orp; do for h in 1 2 3; do echo $s $a $h; done; done; done | xargs -P 55 -n 3 bash -c 'one "$@"' _
echo done
