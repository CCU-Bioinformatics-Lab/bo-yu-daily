#!/bin/bash
# Holdout mhold 27001-27120 (PROTOCOL 12-19): offsets 0-59 as chold (12 trunk only, K 2-5 x 12), 60-89 alpha 5 + 20% truncal, 90-119 alpha 0.5 + 70% truncal (K 2-4)
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
H=$R/autoexp/20261218/real11; export M6_PAR="$(awk '{print $4,$6,$8,$10}' $H/cal.txt)"
sim(){ s=$1; W=$X/sets/mhold/s$s; mkdir -p $W/work; [ -s $W/in/pairs.tsv ] && return; o=$(( s - 27001 ))
  if [ $o -lt 12 ]; then echo "clone T root 1.0 1000" > $W/work/d.tsv; B="--design $W/work/d.tsv"; elif [ $o -lt 60 ]; then B="--n-clones $(( (o - 12) / 12 + 2 )) --n-snv 1000"
  elif [ $o -lt 90 ]; then B="--n-clones $(( o % 3 + 2 )) --n-snv 1000 --clone-alpha 5 --prop-truncal-snvs 0.2"; else B="--n-clones $(( o % 3 + 2 )) --n-snv 1000 --clone-alpha 0.5 --prop-truncal-snvs 0.7"; fi
  $X/bin/diplosim_rs $B --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --artifact-frac 0 \
    --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads \
    --site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48 --depth-disp 0.2 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "SIMFAIL $s"; }
export -f sim; seq 27001 27120 | xargs -P 20 -I{} bash -c "sim {}"
ls -d $X/sets/mhold/s*/in | sed 's,/in$,,' | xargs -P 50 -I{} sh -c "[ -s {}/kpath6c.tsv ] || timeout 10000 python3 $H/m6c.py {} > {}/work/m6c.log 2>&1 || echo FAIL {}"
ls -d $X/sets/mhold/s*/in | sed 's,/in$,,' | xargs -P 50 -I{} python3 $R/autoexp/20261218/score/ident_c.py {}
bash $H/arms2.sh mhold; echo BASEDONE; M6D_OFF=size bash $H/run6.sh mhold; echo ALLDONE
