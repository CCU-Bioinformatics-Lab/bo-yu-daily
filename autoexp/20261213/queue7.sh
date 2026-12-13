#!/bin/bash
# queue6 (15:27): after q5, tumor-only calibrated set (cal_to): baseline + oracle + HP hard filter.
cd /bip8_disk/boyu114/main_work
env DS=/bip8_disk/boyu114/autoexp_20261213_data/bin/diplosim_af bash autoexp/20261213/base/run_ds.sh cal_to --noise-profile ont --artifact-frac 1.81 --artifact-from /bip8_disk/boyu114/autoexp_20261213_data/calib/fp_rates_clairs_to.tsv
bash autoexp/20261213/m1/run.sh tune/cal_to oracle hphard
echo done
