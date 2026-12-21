#!/bin/bash
# E2 variant data (sets_var/$VTAG); usage: VTAG=<tag> bash eval_var.sh <arm> "<sets>" "<draws>" [parallel]   runs arms/<arm>.sh on every tree; outputs in $DATA/runs/<arm>/<set>/s<seed>/r<r>/
export DATA=/bip8_disk/boyu114/autoexp_20261221_data A=$1 HERE=$(dirname $(readlink -f $0)) OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
one(){ S=$1; s=$2; r=$3; I=$DATA/sets_var/$VTAG/$S/s$s/r$r/in; O=$DATA/runs/$A/$S/s$s/r$r; [ -s $O/tree.nwk ] && return; mkdir -p $O; ulimit -v 8000000
  t=$(date +%s); timeout 3600 bash $HERE/arms/$A.sh $I $O > $O/arm.log 2>&1 || echo "FAIL $A $S $s $r"; echo "$A $S $s $r $(( $(date +%s)-t ))" >> $DATA/runs/$A/time.log; }
export -f one; mkdir -p $DATA/runs/$A
for S in $2; do for s in $(tail -n +2 $HERE/sets/$S.tsv | cut -f2); do for r in $3; do echo $S $s $r; done; done; done | xargs -P ${4:-30} -n 3 bash -c 'one "$@"' _
echo "DONE $A $(date +%T)"
