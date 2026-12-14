#!/bin/bash
# R4: haploclone hpp (real/run_hc.sh) seeds 1/4/5 on PacBio set <name>, in parallel. usage: bash run_hpp.sh <name>
D=/bip8_disk/boyu114/autoexp_20261213b_data/real_pb
for h in 1 4 5; do bash /bip8_disk/boyu114/main_work/autoexp/20261213b/real/run_hc.sh $D/$1 $h & done; wait
