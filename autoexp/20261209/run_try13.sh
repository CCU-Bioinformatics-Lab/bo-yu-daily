#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main
for g in "leak_r0.006/c3 l06c3" "leak_r0.006/c5 l06c5" "leak_r0.012/c3 l12c3" "leak_r0.012/c5 l12c5" "hprho_0.006/c3 h06c3" "hprho_0.006/c5 h06c5" "noise_r0/c3 n0c3"; do set -- $g
  bash $B/precluster_trunkrho.sh $HC $D/$1 $B/run_try13_$2 951 970; done
echo try13 done
