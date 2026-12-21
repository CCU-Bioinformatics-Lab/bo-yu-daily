#!/bin/bash
# same as oracle_model_m1.sh, run on copy-linked data (eval_cl.sh); separate output folder
exec bash $(dirname $(readlink -f $0))/oracle_model_m1.sh "$@"
