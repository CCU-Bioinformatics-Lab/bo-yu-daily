#!/bin/bash
B=autoexp/20261208b
for n in 3 5; do PAR=20 bash $B/batch.sh $B/precluster_boot_cn.py $B/run_bootcn_c$n /bip8_disk/boyu114/autoexp_20261208b_data/subcn_fraccn/c$n 851 870; done
for set in HG008 HCC1395; do PAR=20 bash $B/batch.sh $B/precluster_boot_cn.py $B/run_bootcn_cn_${set}_c3 /bip8_disk/boyu114/autoexp_20261208b_data/cn/${set}_c3 801 820; done
echo all done
