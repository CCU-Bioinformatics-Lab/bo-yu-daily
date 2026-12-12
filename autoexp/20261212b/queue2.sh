#!/bin/bash
# After m4: read-error stress set c100d25e (--pair-read-error 0.01), s17 with diplosim seed 1017, then pa arm on it.
cd /bip8_disk/boyu114/main_work
until grep -q '^done' autoexp/20261212b/jobs/m4.log 2>/dev/null && [ $(grep -c '^done' autoexp/20261212b/jobs/m4.log) -ge 4 ]; do sleep 30; done
G=autoexp/20261212b/g1/run_grid2.sh
bash $G c100d25e 100000 25 40 "--pair-read-error 0.01"
sed -e 's/^SEEDS=.*/SEEDS="17"/' -e 's/--seed \$s --out/--seed 1017 --out/' $G > /tmp/claude-1024/s/788952934963/scratchpad/g2_17.sh
bash /tmp/claude-1024/s/788952934963/scratchpad/g2_17.sh c100d25e 100000 25 40 "--pair-read-error 0.01"
bash autoexp/20261212b/m4/run_pa.sh c100d25e pa
echo queue2 done
