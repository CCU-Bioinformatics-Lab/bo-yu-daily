#!/bin/bash
# Holdout (PROTOCOL append): seeds 2001-2120 (K 3/4/5), settings L36 L20 L111 L36e; baseline hpp seeds 1/4/5 + scratch (frozen md5 741c4cf4).
# Output $D/hold/<set>/s<s>/{in,base_h<h>_map.*,scratch_map.*}; trace dirs stay in work/.
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
cfg() { case $1 in L36) echo "--read-length 36000 --snvs-per-mb 5.3";; L20) echo "--read-length 20000 --snvs-per-mb 5";;
  L111) echo "--read-length 111000 --snvs-per-mb 5.3";; L36e) echo "--read-length 36000 --snvs-per-mb 5.3 --pair-read-error 0.026";; esac; }
kof() { if [ $1 -le 2040 ]; then echo 3; elif [ $1 -le 2080 ]; then echo 4; else echo 5; fi; }
sim() { S=$1; s=$2; W=$D/hold/$S/s$s; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones $(kof $s) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 $(cfg $S) --seed $s --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
run() { S=$1; s=$2; h=$3; W=$D/hold/$S/s$s
  if [ $h = sc ]; then [ -s $W/scratch_map.nwk ] || python3 $R/autoexp/20261213b/scratch/scratch_method.py $W > $W/work/sc.log 2>&1; return; fi
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
export -f cfg kof sim run; export D B R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for S in L36 L36e L20 L111; do for s in $(seq 2001 2120); do echo "$S $s"; done; done | xargs -P 25 -n 2 bash -c 'sim $0 $1'
for S in L36 L36e L20 L111; do for h in sc 1 4 5; do for s in $(seq 2001 2120); do echo "$S $s $h"; done; done; done | xargs -P 25 -n 3 bash -c 'run $0 $1 $2'
echo done
