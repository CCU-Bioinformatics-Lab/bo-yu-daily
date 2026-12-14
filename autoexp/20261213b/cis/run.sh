#!/bin/bash
# autoexp 20261213b cis: simulate 3 data versions x seeds 5001-5040 (K=3) and run baseline haploclone (seeds 1/4/5),
# plus the collapse fix on ind and shr. usage: bash run.sh [sim arms, default "uni ind shr"]  (<= 20 parallel jobs)
# stress arms ind30/shr30 = cis frac 0.30: bash run.sh ind30 shr30
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; C=$D/cis; B=$D/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261213b/cis
BASE="--n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3"
cfg() { case $1 in uni) echo "";; ind) echo "--cis-cluster-frac 0.07";; shr) echo "--cis-cluster-frac 0.07 --cis-shared-reads";;
  ind30) echo "--cis-cluster-frac 0.3";; shr30) echo "--cis-cluster-frac 0.3 --cis-shared-reads";; esac; }
sim() { A=$1; s=$2; W=$C/$A/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $C/bin/diplosim_cis $BASE $(cfg $A) --seed $s --out $W/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null; }
  if [ $A != uni ]; then V=$C/${A}_col/s$s; mkdir -p $V/work; [ -s $V/in/members.tsv ] || python3 -I $X/collapse.py $W/sim $W/in $V/in > $V/collapse.txt; fi; }
run() { A=$1; s=$2; h=$3; W=$C/$A/s$s
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] && return
  case $A in *_col) M=$W/work/raw_h${h}_map.tsv;; *) M=$W/base_h${h}_map.tsv;; esac
  $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $M -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1 || return
  case $A in *_col) python3 -I $X/expand.py $W/in/members.tsv $M $W/base_h${h}_map.tsv;; esac; }
export -f cfg sim run; export C B R X BASE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SIMS=${*:-uni ind shr}; RUNS=$(for A in $SIMS; do echo -n "$A "; [ $A != uni ] && echo -n "${A}_col "; done)
for A in $SIMS; do for s in $(seq 5001 5040); do echo "$A $s"; done; done | xargs -P 20 -n 2 bash -c 'sim $0 $1'
for h in 1 4 5; do for A in $RUNS; do for s in $(seq 5001 5040); do echo "$A $s $h"; done; done; done | xargs -P 20 -n 3 bash -c 'run $0 $1 $2'
echo done
