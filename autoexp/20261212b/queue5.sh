#!/bin/bash
cd /bip8_disk/boyu114/main_work/autoexp/20261212b
bash hold/scan2.sh > hold/shapes2.txt
awk '$2=="linear"' hold/shapes2.txt | head -50 | cut -f1 | tr '\n' ' ' > hold/lin2.txt
awk '$2=="branch"' hold/shapes2.txt | head -50 | cut -f1 | tr '\n' ' ' > hold/br2.txt
until grep -q 'queue4 done' jobs/q4.log 2>/dev/null; do sleep 30; done
bash hold/run2.sh
echo queue5 done
