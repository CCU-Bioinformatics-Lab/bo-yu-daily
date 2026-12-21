#!/bin/bash
# review: same as jcn_m1b_na.sh on sets_var/art1
exec bash $(dirname $(readlink -f $0))/jcn_m1b_na.sh "$@"
