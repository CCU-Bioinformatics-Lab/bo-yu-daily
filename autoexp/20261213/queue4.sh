#!/bin/bash
# queue4 (14:28): M2 priority filters first, then the holdout, then the rest.
cd /bip8_disk/boyu114/main_work
bash autoexp/20261213/m2/run.sh end 0.0339 0.041
bash autoexp/20261213/m2/run.sh lr 0.0256 0.084
bash autoexp/20261213/m2/run.sh dens 0.0063 0.041
bash autoexp/20261213/hold/run.sh
bash autoexp/20261213/m2/run.sh div 0.0660 0.038
bash autoexp/20261213/m2/run.sh all 0.0016 0.215
bash autoexp/20261213/m2/run.sh norm 0.0498 0.116
echo done
