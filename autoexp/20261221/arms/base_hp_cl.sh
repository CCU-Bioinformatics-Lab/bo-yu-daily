#!/bin/bash
# same as base_hp.sh, run on copy-linked data (eval_cl.sh); separate output folder
exec bash $(dirname $(readlink -f $0))/base_hp.sh "$@"
