#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data; H=/bip8_disk/boyu114/autoexp_20261208_holdout/work; HC=$D/bin/haploclone_main
for g in "$O/cn/HG008_c3 cnHG 801 820" "$O/cn/HCC1395_c3 cnHCC 801 820" "$H hold3 101 120" "$O/work5_hold w5 401 440" "$D/subcn_ceil/c3 subc3 851 870" "$D/subcn_ceil/c5 subc5 851 870" "$D/leak_r0.006/c3 l06c3 951 970" "$D/leak_r0.006/c5 l06c5 951 970" "$D/leak_r0.012/c3 l12c3 951 970" "$D/leak_r0.012/c5 l12c5 951 970" "$D/hprho_0.006/c3 h06c3 951 970" "$D/hprho_0.006/c5 h06c5 951 970"; do set -- $g
  bash $B/precluster_gated.sh $HC $1 $B/run_try15_$2 $3 $4; done
echo try15 done
