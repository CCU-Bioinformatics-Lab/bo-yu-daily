#!/bin/bash
# Review supplementary sets. usage: bash rv.sh <set> <seed_first> <n> "<extra diplosim args>" <bin: rs|so> <arms...>
# env RL (read length, default 36000), DEN (SNVs/Mb, default 5.3).
# arms: a7c, m2, m2b (env M2B_*), v_m2 / v_a7c (same tree, pairs reduced to one zero row). K: 3/4/5 in thirds of n.
set -u
S=$1; S0=$2; N=$3; EXTRA=$4; BIN=$5; shift 5; ARMS="$*"
D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin/diplosim_$BIN; R=/bip8_disk/boyu114/main_work; X=$R/autoexp/20261214; Y=$R/autoexp/20261215
kof() { o=$(( $1 - S0 )); t=$(( N / 3 )); if [ $o -lt $t ]; then echo 3; elif [ $o -lt $(( 2 * t )) ]; then echo 4; else echo 5; fi; }
sim() { W=$D/$S/s$1; mkdir -p $W/work
  [ -s $W/in/pairs.tsv ] || { $B --n-clones $(kof $1) --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length ${RL:-36000} --snvs-per-mb ${DEN:-5.3} --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 \
    $EXTRA --seed $1 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }
  V=$D/${S}_v/s$1; mkdir -p $V/work $V/in; [ -s $W/in/pairs.tsv ] && { cp $W/in/*.tsv $V/in/; { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==2{printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3}' $W/in/pairs.tsv; } > $V/in/pairs.tsv; }; true; }
arm() { s=$1; a=$2; W=$D/$S/s$s; [ "${a#v_}" != "$a" ] && { W=$D/${S}_v/s$s; a=${a#v_}; }; [ -s $W/in/pairs.tsv ] || return
  [ -s $W/${a}_map.nwk ] && return
  case $a in
    a7c) A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 ;;
    m2) A7_RV=4.72 A7_ARM=m2 SC7_E=0.016 timeout 3600 python3 $Y/m2/m2.py $W 0.014 ;;
    m2b) A7_RV=4.72 A7_ARM=m2b SC7_E=0.016 timeout 3600 python3 $Y/m2/m2b.py $W 0.014 ;;
  esac > $W/work/$a.log 2>&1 || echo $W $a FAIL; }
export -f kof sim arm; export RL DEN S S0 N EXTRA D B R X Y M2B_PI M2B_RATE M2B_R0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq $S0 $(( S0 + N - 1 )) | xargs -P 20 -I{} bash -c 'sim {}'
for s in $(seq $S0 $(( S0 + N - 1 ))); do for a in $ARMS; do echo $s $a; done; done | xargs -P 36 -n 2 bash -c 'arm $0 $1'
echo done
