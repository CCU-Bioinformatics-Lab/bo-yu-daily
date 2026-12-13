#!/bin/bash
# Holdout (PROTOCOL: seeds 1001-1040 K3, 1041-1080 K4, 1081-1120 K5; purity 1.0 / 0.7; used once).
# Sets: hold/cal_tn (all HG008 T/N FPs), hold/m2_hp, hold/m2_end (FPs surviving the frozen HP / read-end rule; TP dropped at rate).
set -u
N=/bip8_disk/boyu114/autoexp_20261213_data; B=$N/bin; T=/bip8_disk/boyu114/main_work/tools; R=/bip8_disk/boyu114/main_work/autoexp/20261213
sim() { Z=$1; TAB=$2; FRAC=$3; TPR=$4; k=$5; s=$6; p=$7; W=$N/hold/$Z/p$p/s$s; [ -s $W/in/pairs.tsv ] && return 0; mkdir -p $W
  for ds in $s 1$s 2$s; do $B/diplosim_af --n-clones $k --n-snv 1000 --coverage 40 --min-tumour-purity $p --max-tumour-purity $p --read-length 20000 --snvs-per-mb 5 --seed $ds --noise-profile ont --artifact-frac $FRAC --artifact-from $TAB --out $W/sim > $W/sim.log 2>&1 && break; done
  python3 $T/diplosim_to_haploclone.py $W/sim $W/raw > $W/conv.log 2>&1 && python3 $R/m2/drop_tp.py $W/raw $W/in $TPR $s; }
hc() { W=$1; h=$2; I=$W/in; O=$W/hpp/h$h; mkdir -p $O; [ -s $O/map.nwk ] && return 0
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1; }
export -f sim hc; export N B T R OMP_NUM_THREADS=1
SETS="cal_tn:$N/calib/fp_rates_clairs_tn.tsv:0.153:0 m2_hp:$N/m2/fp_rates_hp.tsv:0.1453:0.005 m2_end:$N/m2/fp_rates_end.tsv:0.0339:0.041"
for S in $SETS; do IFS=: read Z TAB FRAC TPR <<< "$S"
  for p in 1.0 0.7; do for s in $(seq 1001 1120); do k=$(( (s-1001)/40 + 3 )); echo $Z $TAB $FRAC $TPR $k $s $p; done; done; done | xargs -P 25 -n 7 bash -c 'sim "$@"' _
for Z in cal_tn m2_hp m2_end; do for p in 1.0 0.7; do for s in $(seq 1001 1120); do for h in 1 4 5; do echo $N/hold/$Z/p$p/s$s $h; done; done; done; done | xargs -P 25 -n 2 bash -c 'hc "$@"' _
echo done hold
