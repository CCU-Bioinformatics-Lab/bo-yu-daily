#!/bin/bash
# review: same as oracle_model_m1.sh on sets_var/art1
exec bash $(dirname $(readlink -f $0))/oracle_model_m1.sh "$@"
