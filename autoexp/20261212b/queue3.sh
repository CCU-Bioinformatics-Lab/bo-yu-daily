#!/bin/bash
cd /bip8_disk/boyu114/main_work
until grep -q 'queue2 done' autoexp/20261212b/jobs/q2.log 2>/dev/null && grep -q '^done' autoexp/20261212b/jobs/m4c.log 2>/dev/null; do sleep 30; done
bash autoexp/20261212b/hold/run.sh
echo queue3 done
