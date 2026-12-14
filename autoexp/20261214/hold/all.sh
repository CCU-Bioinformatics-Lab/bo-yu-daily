#!/bin/bash
# Holdout H in order: data + SC7 + hpp, then A4/A5, for hbadf, hbad, hpb.
X=/bip8_disk/boyu114/main_work/autoexp/20261214
bash $X/hold/run.sh hbadf; bash $X/hold/run_arms.sh hbadf
bash $X/hold/run.sh hbad;  bash $X/hold/run_arms.sh hbad
bash $X/hold/run_pb.sh hpb; bash $X/hold/run_arms.sh hpb
echo alldone
