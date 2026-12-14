#!/bin/bash
G=/bip8_disk/boyu114/main_work/autoexp/20261212b/g1/run_grid.sh
bash $G c20d5 20000 5 40; bash $G c100d25 100000 25 40; bash $G c100d5 100000 5 40; bash $G c20d25 20000 25 40
bash $G c50d5 50000 5 40; bash $G c50d25 50000 25 40; bash $G c20d5x100 20000 5 100; bash $G c20d25x100 20000 25 100
echo all done
