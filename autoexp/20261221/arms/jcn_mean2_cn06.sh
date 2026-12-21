#!/bin/bash
# V1: jcn_mean2 with CN caller error sd 0.06 (env CNSD, arms/add_cnm.py)
CNSD=0.06 exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
