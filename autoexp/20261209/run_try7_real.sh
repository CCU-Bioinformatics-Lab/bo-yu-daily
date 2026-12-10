#!/bin/bash
# 嘗試 7（verify_2 修正版虛無模擬）用在真實資料，只報告：全部擬合 vs 只擬合 c=1
B=autoexp/20261209; R=/bip8_disk/boyu114/autoexp_20261208b_data; S=$B/verify_2/precluster_mprior_fixnull.py; O=$B/run_try7_real
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
python3 $S $R/hcc1395_real/data_hp.tsv $O/hcc1395_mp.tsv --rho 0.0072 > $O/hcc1395_mp.log 2>&1 &
python3 $S $R/hcc1395_real/data_hp.tsv $O/hcc1395_c1.tsv --rho 0.0072 --only-c1 > $O/hcc1395_c1.log 2>&1 &
python3 $S $R/hg008_real/data_hp.tsv $O/hg008_mp.tsv --rho 0.006 > $O/hg008_mp.log 2>&1 &
python3 $S $R/hg008_real/data_hp.tsv $O/hg008_c1.tsv --rho 0.006 --only-c1 > $O/hg008_c1.log 2>&1 &
wait; echo real7 done
