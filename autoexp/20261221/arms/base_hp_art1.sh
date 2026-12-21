#!/bin/bash
# review: same as base_hp.sh on sets_var/art1
exec bash $(dirname $(readlink -f $0))/base_hp.sh "$@"
