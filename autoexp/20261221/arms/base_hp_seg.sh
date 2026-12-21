#!/bin/bash
# V2: same as base_hp.sh on sets_var/seg (--cn-contiguous)
exec bash $(dirname $(readlink -f $0))/base_hp.sh "$@"
