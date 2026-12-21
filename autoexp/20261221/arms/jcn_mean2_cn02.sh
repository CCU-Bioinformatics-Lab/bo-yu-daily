#!/bin/bash
# review R2: jcn_mean2 with CN caller error sd 0.02
CNSD=0.02 exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
