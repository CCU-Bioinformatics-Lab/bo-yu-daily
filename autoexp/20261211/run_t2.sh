#!/bin/bash
# Probe A2 (autoexp 20261211): cnwgd + --post-wgd-loss 0.3 (real WGD-like single-copy share), o100, F0 F1 F1i.
for p in 0.3 0.5 0.7 0.9; do
  DSIM=/bip8_disk/boyu114/autoexp_20261211_data/bin/diplosim_cn2 PAR=15 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_grid3.sh cnwgdL_p${p}_o100 100 \
    "--min-tumour-purity $p --max-tumour-purity $p --prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true --post-wgd-loss 0.3" "F0 F1 F1i"
done
