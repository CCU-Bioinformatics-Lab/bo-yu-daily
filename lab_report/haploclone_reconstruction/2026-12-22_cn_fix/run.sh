#!/bin/bash
# usage: bash run.sh [parallel]   every arm x 10 trees x 3 draws; outputs $DATA/runs/<arm>/N1/s<seed>/r<r>/
export HERE=$(dirname $(readlink -f $0)) DATA=/bip8_disk/boyu114/cn_fix_20261222_data B=/bip8_disk/boyu114/autoexp_20261221_data/bin AX=/bip8_disk/boyu114/main_work/autoexp/20261221/arms
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ A=$1 s=$2 r=$3 PL=$4; W=$DATA/sets_cl/N1/s$s/r$r; I=$W/in; [[ $A == *_old ]] && I=$W/in_legacy; O=$DATA/runs/$A/N1/s$s/r$r; [ -s $O/tree.nwk ] && return; mkdir -p $O; ulimit -v 8000000
  J="--precluster-joint --joint-cn --joint-cn-sub-m1 --joint-errors $PL --own-hp-counts -d binomial"; M="-b 1000 -n 3000 --num-chains 4 --seed 1"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1' $I/data_hp.tsv > $O/a1.tsv
  G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
  { case $A in
    base*) X=$B/haploclone_joint_purity; timeout 3600 $X $G run -i $O/a1.tsv -o $O/run -d binomial $M && $X $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk;;
    int*)  X=$B/haploclone_jcn_m1b; timeout 3600 $X $G run -i $O/a1.tsv -o $O/run $J $M && $X $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk;;
    mean*) X=$B/haploclone_jcn_mean2; timeout 3600 $X $G run -i $O/a1.tsv -o $O/run $J --joint-cn-mean $M && $X $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk;;
    oracle*) bash $HERE/oracle.sh $I $O $PL;;
  esac; } > $O/arm.log 2>&1 || echo "FAIL $A $s $r"; }
export -f one
for A in base int mean oracle base_old int_old; do tail -n +2 $HERE/N1.tsv | while IFS=$'\t' read -r -a f; do for r in 0 1 2; do echo $A ${f[1]} $r ${f[-1]}; done; done; done | xargs -P ${1:-40} -n 4 bash -c 'one "$@"' _
echo "DONE $(date +%T)"
