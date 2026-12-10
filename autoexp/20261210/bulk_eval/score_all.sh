#!/bin/bash
# usage: score_all.sh <config>   -> mean row per line for simbulk/<line>_<config>_s{1,2,3}
O=/bip8_disk/boyu114/autoexp_20261210_data/simbulk
P=/bip8_disk/boyu114/autoexp_20261210_data/real/bulk
H=/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv
E=/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval/eval_bulk.py
c=$1
for l in HG008 HCC1395 H2009 HCC1937 HCC1954 H1437; do
  if [ "$l" = HG008 ]; then r=$H; else r=$P/$l.snv.tsv.gz; fi
  [ -d $O/${l}_${c}_s1 ] || continue
  python3 $E $l $r $O/${l}_${c}_s1 $O/${l}_${c}_s2 $O/${l}_${c}_s3 | tail -1 | sed "s/^/$c\t/"
done
