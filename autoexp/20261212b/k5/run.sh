#!/bin/bash
# K5: does M4 hold for 5-clone trees? 1+1, 1000 SNVs, purity 1, 40x; dense (c100d25) and realistic (c20d5); seeds 601-650 (random
# CONIPHER shapes, 5 clones). Arms hpp / pa (M4) / orp (true clusters), seeds 1 4 5. Waits for p1.
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b; T=/bip8_disk/boyu114/main_work/tools
until grep -q '^done' $R/jobs/p1.log 2>/dev/null; do sleep 30; done
sim() { c=$1; s=$2; W=$N/k5/$c/s$s; mkdir -p $W/pa; [ -s $W/in/pairs.tsv ] && return 0
  if [ $c = c100d25 ]; then RL=100000; D=25; else RL=20000; D=5; fi
  for ds in $s 1$s 2$s; do $B/diplosim_main --n-clones 5 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length $RL --snvs-per-mb $D --seed $ds --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/in > $W/conv.log 2>&1 &&
  awk -F'\t' 'NR==1{print "mutation_id\tsample_id\tcluster_id"; next} {print $1"\tS1\t"$2}' $W/in/truth.tsv > $W/oracle.tsv; }
hc() { W=$1; arm=$2; h=$3; I=$W/in; O=$W/$arm/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"; X=""
  [ $arm = orp ] && X="-c $W/oracle.tsv"
  [ $arm = pa ] && X="-c $W/pa/clusters.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv $X -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
pa() { W=$1; [ -s $W/pa/clusters.tsv ] || python3 $R/m4/pairassign.py $W/in/data_hp.tsv $W/in/pairs.tsv $W/hpp/h1/run.precluster.tsv $W/pa/clusters.tsv.tmp > $W/pa/pa.log 2>&1 && mv $W/pa/clusters.tsv.tmp $W/pa/clusters.tsv; }
export -f sim hc pa; export N B R T OMP_NUM_THREADS=1
for c in c100d25 c20d5; do for s in $(seq 601 650); do echo $c $s; done; done | xargs -P 25 -n 2 bash -c 'sim "$@"' _
WS="$(for c in c100d25 c20d5; do for s in $(seq 601 650); do echo $N/k5/$c/s$s; done; done)"
for W in $WS; do for h in 1 4 5; do echo $W hpp $h; echo $W orp $h; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
for W in $WS; do echo $W; done | xargs -P 25 -I{} bash -c 'pa {}'
for W in $WS; do for h in 1 4 5; do echo $W pa $h; done; done | xargs -P 25 -n 3 bash -c 'hc "$@"' _
echo done
