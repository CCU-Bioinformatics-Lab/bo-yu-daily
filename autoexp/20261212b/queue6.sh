#!/bin/bash
# G2: realistic density (5 SNV/Mb): read length 20/50/100 kb x depth 40/100x, arms hpp pa orp, seeds 1 4 5.
G=/bip8_disk/boyu114/main_work/autoexp/20261212b/g1/run_grid3.sh
for x in "c20d5 20000 5 40" "c50d5 50000 5 40" "c100d5 100000 5 40" "c20d5x100 20000 5 100" "c50d5x100 50000 5 100" "c100d5x100 100000 5 100"; do bash $G $x; done
echo queue6 done
