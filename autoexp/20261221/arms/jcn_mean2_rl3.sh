#!/bin/bash
# E2: same as jcn_mean2.sh on sets_var/rl3
exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
