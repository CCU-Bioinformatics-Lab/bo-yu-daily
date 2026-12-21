#!/bin/bash
# V2: same as jcn_m1b_na.sh on sets_var/seg
exec bash $(dirname $(readlink -f $0))/jcn_m1b_na.sh "$@"
