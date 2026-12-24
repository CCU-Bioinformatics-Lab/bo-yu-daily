#!/bin/bash
# Extra arm added after the main result: PyClone-VI default mix-weight prior (1) + PhyClone. Same frozen data (links), same program with two strings changed.
# usage: bash run_phy1.sh <jobs>
set -e
A=/bip8_disk/boyu114/autoexp_runs/data/validation_20261223; B=${A}_phy1; H=$(dirname $(readlink -f $0)); SETS=base,clone5,uneven,purity06,snv500
cd $H; sha256sum --quiet -c frozen.sha256
mkdir -p $B/crate/src; cp Cargo.toml *.tsv $B/crate/
sed -e "s#^const DATA: .*#const DATA: \&str = \"$B\";#" -e 's/--mix-weight-prior 1000 -r/--mix-weight-prior 1 -r/' src/main.rs > $B/crate/src/main.rs
diff src/main.rs $B/crate/src/main.rs || true
for s in ${SETS//,/ }; do for t in $(tail -n +2 $s.tsv | cut -f1); do mkdir -p $B/$s/s$t; for x in $A/$s/s$t/*; do [ $(basename $x) = phy ] || ln -sfn $x $B/$s/s$t/$(basename $x); done; done; done
ln -sfn $A/bin $B/bin
(cd $B/crate && cargo build --release -q)
V=$(ls $B/crate/target/release/validation)
date +%T; nice -n 10 $V run $SETS phy $1; date +%T
$V score $SETS > $H/score_phy1.txt; $V score $SETS --rows > $H/score_phy1_rows.txt
