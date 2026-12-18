#!/bin/bash
# Sensitivity of the FROZEN M6c (level 1%) and B1 (parameters from cref / noise_c.npz):
#  alt  = 120 new trees from other priors than the method's: seed offset 0-59 clone-alpha 5 (even clones) + 20% truncal SNVs; 60-119 clone-alpha 0.5 (uneven) + 70% truncal; K 2,3,4
#  nmis = the nfix data (fixed 50, 1.3% bad sites at 40%, spread 1.4) analysed with the 0.45% parameters -> bad sites 3x more than the method assumes
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
H=$R/autoexp/20261218/real11; export M6_PAR="$(awk '{print $4,$6,$8,$10}' $H/cal.txt)"
sim(){ s=$1; W=$X/sets/alt/s$s; mkdir -p $W/work; [ -s $W/in/pairs.tsv ] && return
  o=$(( s - 26001 )); K=$(( o % 3 + 2 )); if [ $o -lt 60 ]; then A="--clone-alpha 5 --prop-truncal-snvs 0.2"; else A="--clone-alpha 0.5 --prop-truncal-snvs 0.7"; fi
  $X/bin/diplosim_rs --n-clones $K --n-snv 1000 $A --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --artifact-frac 0 \
    --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads \
    --site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48 --depth-disp 0.2 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null || echo "SIMFAIL $s"; }
export -f sim; seq 26001 26120 | xargs -P 30 -I{} bash -c "sim {}"
for d in $X/sets/nfix/s*; do t=$X/sets/nmis/${d##*/}; mkdir -p $t/work; ln -sfn $d/in $t/in; ln -sfn $d/work/a1.tsv $t/work/a1.tsv; ln -sfn $d/ident_n.tsv $t/ident_c.tsv; done
ls -d $X/sets/alt/s*/in $X/sets/nmis/s*/in | sed 's,/in$,,' | xargs -P 80 -I{} sh -c "[ -s {}/kpath6c.tsv ] || timeout 10000 python3 $H/m6c.py {} > {}/work/m6c.log 2>&1 || echo FAIL {}"
python3 $R/autoexp/20261218/m5/decide.py 0.01 m6c kpath6c.tsv alt nmis
bash $H/arms2.sh alt; ls -d $X/sets/alt/s*/in | sed 's,/in$,,' | xargs -P 70 -I{} python3 $R/autoexp/20261218/score/ident_c.py {}
for S in alt nmis; do bash $R/autoexp/20261218/b1/go.sh $S $R/autoexp/20261218/b1/noise_c.npz; done; echo ALLDONE
