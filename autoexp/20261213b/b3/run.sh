#!/bin/bash
# B3: mixed-K tuning seeds 3001-3120 (K 3/4/5 by 40s, L36) with per-read base errors (diplosim branch read-error-20261214).
# Settings (all with --noise-profile ont --artifact-frac 0 = HP mis-tag 0.002, no artefact SNVs):
#   ont: --read-alt-to-ref 0.026 --read-ref-to-alt 0.008   SC4 eps 0.026, SC7 SC7_E 0.026 eps 0.026
#   pb:  --read-alt-to-ref 0.004 --read-ref-to-alt 0.0016  SC4 eps 0.004, SC7 SC7_E 0.004 eps 0.004
# Arms: haploclone baseline seeds 1/4/5 (= sets/run_set.sh run), SC4 (n1/sc4_na.py, frozen sc4.py), SC7 (r3/sc7_na.py, frozen sc7.py).
# usage: bash run.sh [settings...]   output /bip8_disk/boyu114/autoexp_20261213b_data/b3/<setting>/s<seed>/
set -u
D=/bip8_disk/boyu114/autoexp_20261213b_data; B=$D/bin; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261213b
SIM=$D/b3/bin/diplosim_new   # built from /bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_err (commit d058c8d)
SETS="${*:-ont pb}"
err() { case $1 in ont) echo "0.026 0.008";; pb) echo "0.004 0.0016";; esac; }
kof() { o=$(( $1 - 3001 )); if [ $o -lt 40 ]; then echo 3; elif [ $o -lt 80 ]; then echo 4; else echo 5; fi; }
sim() { W=$D/b3/$1/s$2; mkdir -p $W/work; set -- $1 $2 $(err $1)
  [ -s $W/in/pairs.tsv ] || { $SIM --n-clones $(kof $2) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref $3 --read-ref-to-alt $4 \
    --seed $2 --out $W/work/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }; }
run() { W=$D/b3/$1/s$2; h=$3
  P="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  [ -s $W/base_h${h}_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $W/in/data_hp.tsv -o $W/work/b$h -d binomial -b 1000 -n 3000 --seed $h > $W/work/b$h.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/work/b$h -o $W/base_h${h}_map.tsv -t $W/base_h${h}_map.nwk >> $W/work/b$h.log 2>&1; }; }
sc4() { W=$D/b3/$1/s$2; e=$(err $1); e=${e% *}; [ -s $W/sc4_map.nwk ] || python3 $X/n1/sc4_na.py $W $e > $W/work/sc4.log 2>&1; }
sc7() { W=$D/b3/$1/s$2; e=$(err $1); e=${e% *}; [ -s $W/sc7_map.nwk ] || SC7_E=$e python3 $X/r3/sc7_na.py $W $e > $W/work/sc7.log 2>&1; }
export -f err kof sim run sc4 sc7; export D B R X SIM OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for S in $SETS; do for s in $(seq 3001 3120); do echo "$S $s"; done; done | xargs -P 25 -n 2 bash -c 'sim $0 $1'
{ for S in $SETS; do for s in $(seq 3001 3120); do echo "sc4 $S $s x"; echo "sc7 $S $s x"; for h in 1 4 5; do echo "run $S $s $h"; done; done; done; } | xargs -P 25 -n 4 bash -c '$0 $1 $2 $3'
echo done
