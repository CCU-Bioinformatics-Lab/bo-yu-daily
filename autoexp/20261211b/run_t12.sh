#!/bin/bash
# T12: FC (frozen cooc.py) on realistic pair data (copy-tree sets + 0.8% read error), held-out, D 42 then 21.
X=/bip8_disk/boyu114/main_work/autoexp/20261211b/cooc/run_cooc2.sh
for D in 42 21; do for O in 200 300; do PAR=20 bash $X $O "cnwgd cnwgdL subwgd cn11" "0.7 0.9" "$D" 0 FC; done; done
