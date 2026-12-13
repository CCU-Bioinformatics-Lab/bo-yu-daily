#!/bin/bash
# queue5 (14:52): after the holdout, stop q4 and run the phasing-failure arms (unph, hpu), then div.
cd /bip8_disk/boyu114/main_work; export AUTOEXP_JOBS=autoexp/20261213/jobs
until grep -q "done hold" autoexp/20261213/jobs/q4.log 2>/dev/null; do sleep 30; done
.claude/skills/autoexp/scripts/job kill q4
bash autoexp/20261213/m2/run.sh unph 0.0977 0.176
bash autoexp/20261213/m2/run.sh hpu 0.0900 0.181
bash autoexp/20261213/m2/run.sh div 0.0660 0.038
echo done
