#!/bin/bash
# C5 probe (outer 2, candidate C3 of the direction subagent): near-clonal clade DETECTION in a trunk-heavy tree.
# diplosim --design: neg = trunk only (1000 SNVs); pos = trunk (900) -> clade A at CCF X (100 SNVs). Same noise as base/run.sh.
# Arms: A7 (pairs) and A7 VAF-only (one zero pair row). Statistic: the K=1->2 LR T and its bootstrap p from the A7 log.
# usage: bash run.sh <X: 0 for negative> [n_seeds]
set -u
X=$1; N=${2:-20}; S=c5_x$X; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; B=/bip8_disk/boyu114/autoexp_20261215_data/bin; R=/bip8_disk/boyu114/main_work; A=$R/autoexp/20261214
sim() { W=$D/$S/s$1; mkdir -p $W/work
  if [ "$X" = "0" ]; then printf 'clone T root 1.0 1000\n' > $W/work/design.tsv; else printf 'clone T root 1.0 900\nclone A T %s 100\n' $X > $W/work/design.tsv; fi
  [ -s $W/in/pairs.tsv ] || { $B/diplosim_rs --design $W/work/design.tsv --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
    --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 \
    --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --site-error-disp 6 --depth-disp 0.2 \
    --seed $1 --out $W/work/sim > $W/work/sim.log 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/work/sim $W/in > /dev/null; }
  V=$D/${S}_v/s$1; mkdir -p $V/work $V/in; cp $W/in/*.tsv $V/in/
  { head -1 $W/in/pairs.tsv; awk -F'\t' 'NR==2{printf "%s\t%s\t%s\t0\t0\t0\t0\n",$1,$2,$3}' $W/in/pairs.tsv; } > $V/in/pairs.tsv; }
arm() { W=$1; [ -s $W/a7c_map.nwk ] || A7_RV=4.72 A7_ARM=a7c SC7_E=0.016 timeout 2700 python3 $A/a7/sc7od_na.py $W 0.014 > $W/work/a7c.log 2>&1 || echo $W FAIL; }
export -f sim arm; export X S D B R A OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq 7001 $(( 7000 + N )) | xargs -P 16 -I{} bash -c 'sim {}'
for s in $(seq 7001 $(( 7000 + N ))); do echo $D/$S/s$s; echo $D/${S}_v/s$s; done | xargs -P 16 -I{} bash -c 'arm {}'
echo done
