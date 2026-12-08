#!/bin/bash
# attempt 8: corrected-EM bootstrap on all five tree sets, one after another (PAR 30)
B=autoexp/20261208b
PAR=30 bash $B/batch.sh $B/precluster_boot2.py $B/run_boot2_c5 /bip8_disk/boyu114/autoexp_20261208_holdout/work5 201 220
PAR=30 bash $B/batch.sh $B/precluster_boot2.py $B/run_boot2_c3t /bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work 1 20
PAR=30 bash $B/batch.sh $B/precluster_boot2.py $B/run_boot2_c3h /bip8_disk/boyu114/autoexp_20261208_holdout/work 101 120
PAR=30 bash $B/batch.sh $B/precluster_boot2.py $B/run_boot2_h5 /bip8_disk/boyu114/autoexp_20261208b_data/work5_hold 401 440
PAR=30 bash $B/batch.sh $B/precluster_boot2.py $B/run_boot2_a03 /bip8_disk/boyu114/autoexp_20261208b_data/work5_a03 501 540
echo all done
