#!/bin/bash
# same as jcn_mean2.sh, run on copy-linked data (eval_cl.sh); separate output folder
exec bash $(dirname $(readlink -f $0))/jcn_mean2.sh "$@"
