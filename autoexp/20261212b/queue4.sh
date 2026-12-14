#!/bin/bash
cd /bip8_disk/boyu114/main_work
until grep -q 'queue3 done' autoexp/20261212b/jobs/q3.log 2>/dev/null; do sleep 30; done
for c in c100d25 c100d25e c100d25c; do bash autoexp/20261212b/m5/run_ps.sh $c ps; done
echo queue4 done
