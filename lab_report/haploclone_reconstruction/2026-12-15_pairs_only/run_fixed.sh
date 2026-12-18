#!/bin/bash
# Same clustering, different tree evidence (2026-12-15, user: 「同統一分群下，純 HP 重建和 read pair 重建的差異」).
# Clusters fixed for every arm with -c = the HP pre-clustering of feature check 1 (hp/s*/run_hp.precluster.tsv).
# Arms (haploclone seed 1, same frozen binary and options as 2026-12-12c/d):
#   fvaf  = base emission (total VAF), no pairs            -> tree from total VAF
#   fhp   = base emission on haplotype counts (hp_counts.py: ref/alt on the SNV's own HP, CN 1+0), no pairs -> tree from HP
#           (A1 itself refuses a cluster file)
#   fpair = base emission + --pairs --pair-weight 100      -> tree (almost) from read pairs
#   fhpp  = haplotype counts (as fhp) + --pairs, weight 1   -> tree from HP + read pairs
#   ohpp  = as fhpp but with the TRUE clusters (-c truth) -> slide 10 split: clustering vs tree shape
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; O=$D/pairsonly_20261215/fixed; H=$(dirname $(readlink -f $0))
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { arm=$1; s=$2; I=$D/pairs/s$s/in; W=$O/s$s; mkdir -p $W; ln -sfn $I $W/in; C=$D/hp/s$s/run_hp.precluster.tsv
  if [ $arm = ohpp ]; then C=$W/truth_c.tsv; awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $I/truth.tsv > $C; fi
  [ -s $W/${arm}_map.tsv ] && return
  case $arm in fvaf) M=base; P="";; fhp) M=base; P=""; [ -s $W/in_hp.tsv ] || python3 -I $H/hp_counts.py $I/data_hp.tsv $W/in_hp.tsv;;
    fpair) M=base; P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --pair-weight 100";;
    fhpp|ohpp) M=base; P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; [ -s $W/in_hp.tsv ] || python3 -I $H/hp_counts.py $I/data_hp.tsv $W/in_hp.tsv;; esac
  IN=$I/data_hp.tsv; case $arm in fhp|fhpp|ohpp) IN=$W/in_hp.tsv;; esac
  OMP_NUM_THREADS=1 $B/haploclone_main --hp-mode $M $P run -i $IN -c $C -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B/haploclone_main --hp-mode $M $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1; }
export -f one; export D B O H
for a in fvaf fhp fpair fhpp ohpp; do for s in $SEEDS; do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
