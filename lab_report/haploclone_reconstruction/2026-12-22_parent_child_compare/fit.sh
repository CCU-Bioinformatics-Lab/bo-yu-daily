#!/bin/bash
# Joint clustering + joint ordering in one command (Rust, the rust_joint arm of ../2026-12-20_joint_rust/run.sh). usage: ls -d <run folders> | bash fit.sh [parallel]
export B=/bip8_disk/boyu114/autoexp_20261218_data/bin/haploclone_joint RAYON_NUM_THREADS=1; ulimit -v 8000000
one(){ W=$1; T=$W/tree; mkdir -p $T; [ -s $T/rust_joint.nwk ] && return; H="--pairs $W/in/pairs.tsv --hp-data $W/in/data_hp.tsv --segments $W/in/segments.tsv"
  $B $H run -i $W/in/data_hp.tsv -o $T/run_rust_joint --precluster-joint --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_rust_joint.log 2>&1 && $B map -i $T/run_rust_joint -o $T/rust_joint.tsv -t $T/rust_joint.nwk > $T/map_rust_joint.log 2>&1 || echo "FAIL $W"; }
export -f one; xargs -P ${1:-60} -I{} bash -c 'one {}'; echo "FITDONE $(date +%T)"
