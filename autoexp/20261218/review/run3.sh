#!/bin/bash
# raw real reads (no read filter) with error parameters fitted on the same real 1+1 sites (cal_real.txt, all sites) -- in-sample, shows whether calibration alone repairs the false splits
export X=/bip8_disk/boyu114/autoexp_20261218_data R=/bip8_disk/boyu114/main_work OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 M6_PAR="0.02545 0.628 0.00447 0.4799"; ulimit -v 6000000
m(){ timeout 5000 python3 $R/autoexp/20261218/real11/m6c.py $1 > $1/work/m6c.log 2>&1 && touch $1/work/pruned.ok || echo "FAIL $1"; }; export -f m
ls -d $X/sets/v_realrawp/s* | xargs -P 25 -I{} bash -c 'm {}'; echo DONE
