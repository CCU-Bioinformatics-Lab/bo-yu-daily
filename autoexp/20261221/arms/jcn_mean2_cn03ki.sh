#!/bin/bash
# S9 check: CN error sd 0.03 on non-integer CN only (integer CN kept exact, so pairs stay)
CNSD=0.03 CNKEEPINT=1 exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
