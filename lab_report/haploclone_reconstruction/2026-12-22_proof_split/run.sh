#!/bin/bash
# usage: bash run.sh <set> <level> "<arms>" "<draws>" [parallel]   -> $DATA/<set>/<level>/s*/r*/<arm>/{map.tsv,tree.nwk}
export HERE=$(dirname $(readlink -f $0)) DATA=/bip8_disk/boyu114/proof_split_20261222_data B=/bip8_disk/boyu114/autoexp_20261221_data/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ A=$1 W=$2 L=$3; I=$W/in O=$W/$A; [ -s $O/tree.nwk ] && return; mkdir -p $O; ulimit -v 8000000; E=ont; [ $L = clean ] && E=clean
  J="--precluster-joint --joint-errors $E --own-hp-counts"; X=$B/haploclone_jcn_rule
  case $A in base) X=$B/haploclone_joint_purity; J=;; joint|joint-np) ;; jart) J="$J --joint-artefact";; jrule) J="$J --precluster-joint-rule --joint-rule-min-reads 2";; v[0-9]*_*) X=$DATA/bin/hp_${A%%_*}; F=${A#*_}   # v1_sba: s = proof split search, b = bad sites estimated, a = artefact component with other-HP reads
      [[ $F == *s* ]] && J="$J --joint-proof-split"; [[ $F == *b* ]] && J="$J --joint-bad-site-est"; [[ $F == *a* ]] && J="$J --joint-artefact --joint-artefact-hp";; esac
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1' $I/data_hp.tsv > $O/a1.tsv
  P=$I/pairs.tsv; [[ $A == *-np ]] && { P=$O/nopairs.tsv; head -1 $I/pairs.tsv > $P; }   # <arm>-np: ablation, no read pairs
  G="--pairs $P --hp-data $O/a1.tsv --segments $I/segments.tsv"
  { timeout 1800 $X $G run -i $O/a1.tsv -o $O/run $J -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 && $X $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk; } > $O/arm.log 2>&1 || echo "FAIL $A $W"; }
export -f one; for a in $3; do for s in $(tail -n +2 $HERE/$1.tsv | cut -f1); do for r in $4; do echo $a $DATA/$1/$2/s$s/r$r $2; done; done; done | xargs -P ${5:-30} -n 3 bash -c 'one "$@"' _; echo "DONE $1 $2 $(date +%T)"
