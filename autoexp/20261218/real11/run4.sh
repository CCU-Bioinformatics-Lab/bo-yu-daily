#!/bin/bash
# Read noise re-matched to REAL HG008 ONT inside true 1+1 regions (badsite/cal_real.txt: bad sites 0.45% at 48%, spread 0.63; the earlier 1.3% counted
# copy-neutral LOH regions as 1+1). Everything else as noise/run.sh. Sets: cref (30 trunk-only trees for calibration), cfix = fixed 50, ctune = tune trees,
# chold = new holdout 25001-25120. Arms: hpr2 hpr1 sc4 and M6c (parameters by ML on cref). usage: bash run.sh <set...>
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
FIX="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim(){ S=$1; s=$2; W=$X/sets/$S/s$s; mkdir -p $W/work; [ -s $W/in/pairs.tsv ] && return
  A="--n-clones 3 --n-snv 1000"; o=$(( (s - 1) % 1000 )); [ $S = cref ] && o=0
  case $S in cfs*) A="$A --read-seed $(( 90000 + ${S#cfs} * 1000 + s ))";; esac
  if [[ $S != cf* ]]; then if [ $o -lt 20 ]; then echo "clone T root 1.0 1000" > $W/work/d.tsv; A="--design $W/work/d.tsv"; else A="--n-clones $(( (o - 20) / 25 + 2 )) --n-snv 1000"; fi; fi
  $X/bin/diplosim_rs $A --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --artifact-frac 0 \
    --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads \
    --site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48 --depth-disp 0.2 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "SIMFAIL $S $s"; }
export -f sim; H=$R/autoexp/20261218/real11
for S in "$@"; do
  case $S in cfix|cfs*) L=$FIX;; cref) L=$(seq 23101 23132);; ctune) L=$(seq 21001 21120);; chold) L=$(seq 25001 25120);; esac
  printf '%s\n' $L | xargs -P 30 -I{} bash -c "sim $S {}"
  if [ $S = cref ]; then python3 $H/cal.py > $H/cal.txt; cat $H/cal.txt; continue; fi
  export M6_PAR="$(awk '{print $4,$6,$8,$10}' $H/cal.txt)"; echo "par $M6_PAR"
  ls -d $X/sets/$S/s*/in | sed 's,/in$,,' | xargs -P 70 -I{} sh -c "[ -s {}/kpath6c.tsv ] || timeout 10000 python3 $H/m6c.py {} > {}/work/m6c.log 2>&1 || echo FAIL {}"
  python3 $R/autoexp/20261218/m5/decide.py 0.05 m6c kpath6c.tsv $S; bash $R/autoexp/20261218/real11/arms2.sh $S; ls -d $X/sets/$S/s*/in | sed "s,/in$,," | xargs -P 70 -I{} python3 $R/autoexp/20261218/score/ident_c.py {}; echo "SETDONE $S"
done
