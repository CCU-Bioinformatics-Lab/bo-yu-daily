#!/bin/bash
# Supplementary experiments asked by the simulated reviewer. Frozen M6c (cal.txt), level 1%. usage: bash run.sh
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
H=$R/autoexp/20261218/real11; cd $R; export M6_PAR="$(awk '{print $4,$6,$8,$10}' $H/cal.txt)"
sim(){ set -- $1; S=$1 s=$2 kind=$3; shift 3; W=$X/sets/$S/s$s; mkdir -p $W/work; [ -s $W/work/a1.tsv ] && return; D=$W/work/d.tsv
  case $kind in solo) echo "clone T root 1.0 1000" > $D;; gap*) d=${kind#gap}; printf 'clone T root 1.0 500\nclone A T 0.5 250\nclone B A %s 250\n' $(awk "BEGIN{print .5-$d}") > $D;;
    k4) printf 'clone T root 1.0 250\nclone A T 0.8 250\nclone B A 0.55 250\nclone C B 0.3 250\n' > $D;; k5) printf 'clone T root 1.0 200\nclone A T 0.8 200\nclone B A 0.55 200\nclone C B 0.3 200\nclone D C 0.1 200\n' > $D;; esac
  if [ $kind = k3 ]; then B="--n-clones 3 --n-snv 1000"; else B="--design $D"; fi
  $X/bin/diplosim_rs $B --seed $s --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 20000 --snvs-per-mb 5 --noise-profile ont --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns \
    --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 $@ --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null &&
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=1' $W/in/data_hp.tsv > $W/work/a1.tsv || echo "SIMFAIL $S $s"; }
export -f sim
N="--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48"; Z="--artifact-frac 0"
{ for c in "z|$Z $N" "art2|--artifact-frac 0.02 $N" "art5|--artifact-frac 0.05 $N" "cis06|$Z $N --cis-cluster-span 1000 --cis-cluster-frac 0.06" "cis20|$Z $N --cis-cluster-span 1000 --cis-cluster-frac 0.2"; do
    for s in $(seq 28001 28025); do echo "v_${c%%|*} $s k3 ${c#*|}"; done; for s in $(seq 28101 28120); do echo "v_${c%%|*} $s solo ${c#*|}"; done; done
  for c in "out2x|--site-error-disp 0.9 --site-error-outlier-frac 0.009 --site-error-outlier-rate 0.48" "out3x|--site-error-disp 0.9 --site-error-outlier-frac 0.0135 --site-error-outlier-rate 0.48" "rate30|--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.30" "disp6|--site-error-disp 6 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48"; do
    for s in $(seq 28201 28225); do echo "v_${c%%|*} $s solo $Z ${c#*|}"; done; done
  for d in 0.05 0.10 0.15 0.20; do for s in $(seq 28301 28315); do echo "v_gap$d $s gap$d $Z $N"; done; done
  for k in k4 k5; do for s in $(seq 28401 28420); do echo "v_$k $s $k $Z $N"; done; done; } > $X/v_list.txt
xargs -a $X/v_list.txt -d '\n' -P 30 -I{} bash -c 'sim "{}"'
python3 autoexp/20261218/review/real.py v_realclean clean; python3 autoexp/20261218/review/real.py v_realraw raw
m(){ [ -s $1/kpath6c.tsv ] || timeout 6000 python3 $R/autoexp/20261218/real11/m6c.py $1 > $1/work/m6c.log 2>&1 || echo "FAIL $1"; }; export -f m
{ ls -d $X/sets/v_real*/s*/in; ls -d $X/sets/v_{art2,art5,cis06,cis20,z,out2x,out3x,rate30,disp6,gap0*,k4,k5}/s*/in; } | sed 's,/in$,,' | xargs -P 95 -I{} bash -c 'm {}'; echo REVIEWDONE
