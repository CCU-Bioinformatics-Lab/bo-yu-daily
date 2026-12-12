#!/bin/bash
# Wait for g1 to finish, then V1 and M3 variants in sequence.
cd /bip8_disk/boyu114/main_work
until grep -q 'all done' autoexp/20261212b/jobs/g1.log 2>/dev/null; do sleep 30; done
bash autoexp/20261212b/v1/run_callable.sh
bash autoexp/20261212b/m3/run_pc.sh binom "--precluster-binomial"
bash autoexp/20261212b/m3/run_pc.sh bic "--precluster-bic"
bash autoexp/20261212b/m3/run_pc.sh rs20 "--precluster-restarts 20"
echo queue done
