#!/bin/bash
# 用 haploclone_gate（08a1628）的 --precluster-gate 重跑，和腳本版 clusters 比對
set -u
B=autoexp/20261209; V=$B/verify_5/gate_rust; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data; H=/bip8_disk/boyu114/autoexp_20261208_holdout/work
HC=$D/bin/haploclone_gate; export HC RAYON_NUM_THREADS=4
for g in "$O/cn/HG008_c3 cnHG 801 820" "$O/cn/HCC1395_c3 cnHCC 801 820" "$H hold3 101 120" "$O/work5_hold w5 401 440" "$D/subcn_ceil/c3 subc3 851 870" "$D/subcn_ceil/c5 subc5 851 870" "$D/leak_r0.006/c3 l06c3 951 970" "$D/leak_r0.006/c5 l06c5 951 970" "$D/leak_r0.012/c3 l12c3 951 970" "$D/leak_r0.012/c5 l12c5 951 970" "$D/hprho_0.006/c3 h06c3 951 970" "$D/hprho_0.006/c5 h06c5 951 970" "$D/conf_leak_r0.006/c3 15c_gated_leak_r0.006_c3 971 990" "$D/conf_leak_r0.006/c5 15c_gated_leak_r0.006_c5 971 990" "$D/conf_leak_r0.012/c3 15c_gated_leak_r0.012_c3 971 990" "$D/conf_leak_r0.012/c5 15c_gated_leak_r0.012_c5 971 990" "$D/conf_clean2/c3 15c_gated_clean2_c3 971 990" "$D/conf_clean2/c5 15c_gated_clean2_c5 971 990"; do set -- $g
  IN=$1; OUT=$V/$2; mkdir -p $OUT; export IN OUT
  seq $3 $4 | xargs -P 10 -I{} bash -c '[ -f $IN/in{}/data_hp.tsv ] || exit 0; $HC run -i $IN/in{}/data_hp.tsv --precluster-gate --precluster-rho 0.01 -o $OUT/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/r_s{}.log 2>&1'
  ref=$B/run_try${2#15c_}; [ "${2:0:3}" = 15c ] && ref=$B/run_try15c_${2#15c_} || ref=$B/run_try15_$2
  same=0; diff=0; for s in $(seq $3 $4); do [ -f $IN/in$s/data_hp.tsv ] || continue
    if cmp -s $OUT/r_s$s.precluster.tsv $ref/clusters_s$s.tsv; then same=$((same+1)); else diff=$((diff+1)); echo "DIFF $2 $s"; fi; done
  echo "$2 same $same diff $diff"
done
echo gate_rust done
