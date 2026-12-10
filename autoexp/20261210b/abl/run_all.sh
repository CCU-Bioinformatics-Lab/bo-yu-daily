#!/bin/bash
# All ablation settings (autoexp 20261210b, PROTOCOL (A) + addendum 1). Run from repo root. Sequential; each cfg PAR=16.
R=autoexp/20261210b/abl/run_cfg.sh
declare -A F=( [leak]="--hp-ref-leak 0.05 --hp-leak-site-frac 0.2" [nb]="--depth-nb-k 100" [rho]="--hp-rho 0.01" \
               [mt]="--hp-mistag 0.002" [rl]="--read-length-shape 2" [cis]="--cis-cluster-frac 0.2 --cis-cluster-span 1000" )
ALL="${F[leak]} ${F[nb]} ${F[rho]} ${F[mt]} ${F[rl]} ${F[cis]}"
for k in leak nb rho mt rl cis; do bash $R only_${k}_o100 100 "${F[$k]}"; done
for k in leak nb rho mt rl cis; do rest=""; for j in leak nb rho mt rl cis; do [ $j = $k ] || rest="$rest ${F[$j]}"; done; bash $R minus_${k}_o100 100 "$rest"; done
for o in 200 300; do bash $R none_o$o $o ""; bash $R all_o$o $o "$ALL"; done
bash $R none_nopairs_o100 100 "" NOPAIRS
for k in rl cis; do bash $R only_${k}_nopairs_o100 100 "${F[$k]}" NOPAIRS; done
echo ALL_DONE
