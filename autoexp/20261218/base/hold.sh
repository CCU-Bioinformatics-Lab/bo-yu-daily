#!/bin/bash
H=$(dirname "$(readlink -f "$0")"); bash $H/gen.sh hold; bash $H/arms.sh hold; bash $H/../score/ident.sh hold; bash $H/../m1/run.sh hold; python3 $H/../m1/decide.py 0.05 m1a05 hold; echo HOLDDONE
