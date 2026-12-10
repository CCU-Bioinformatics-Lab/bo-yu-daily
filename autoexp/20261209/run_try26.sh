#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for n in 3 5; do PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/hg008type/c$n $B/run_try26_pool_c$n 1001 1020 --fixrho 0 --null-pool $D/germline_pool.tsv; done
echo try26 done
