#!/bin/bash
# jcn_m1b without the artefact component (--joint-artefact off)
JOPT= bash $(dirname $(readlink -f $0))/jcn_m1b.sh "$@"
