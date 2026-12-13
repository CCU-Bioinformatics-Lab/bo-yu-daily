#!/bin/bash
# queue2: after q1, the tumor-only calibrated set (cal_to) baseline + M1 filters.
cd /bip8_disk/boyu114/main_work
until grep -q "^done" autoexp/20261213/jobs/q1.log 2>/dev/null && [ $(grep -c "^done" autoexp/20261213/jobs/q1.log) -ge 3 ]; do sleep 30; done
env DS=/bip8_disk/boyu114/autoexp_20261213_data/bin/diplosim_af bash autoexp/20261213/base/run_ds.sh cal_to --noise-profile ont --artifact-frac 1.81 --artifact-from /bip8_disk/boyu114/autoexp_20261213_data/calib/fp_rates_clairs_to.tsv
bash autoexp/20261213/m1/run.sh tune/cal_to oracle hplr hphard
echo done
