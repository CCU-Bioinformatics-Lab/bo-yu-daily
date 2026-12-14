#!/bin/bash
# queue1: wait for m1, then the cal_tn baseline (resumes) and M1 filters on cal_tn. One haploclone queue at a time (<= 25 processes).
cd /bip8_disk/boyu114/main_work
until [ $(grep -c "^done" autoexp/20261213/jobs/m1.log) -ge 2 ]; do sleep 30; done
env DS=/bip8_disk/boyu114/autoexp_20261213_data/bin/diplosim_af bash autoexp/20261213/base/run_ds.sh cal_tn --noise-profile ont --artifact-frac 0.153 --artifact-from /bip8_disk/boyu114/autoexp_20261213_data/calib/fp_rates_clairs_tn.tsv
bash autoexp/20261213/m1/run.sh tune/cal_tn oracle hplr hphard alt3 vafmix
echo done
