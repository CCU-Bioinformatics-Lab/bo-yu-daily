#!/bin/bash
# V2: same as jcn_mean2.sh on sets_var/seg (--cn-contiguous)
exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
