#!/bin/bash
# All arms on the five validation sets; frozen files in frozen.sha256. usage: bash run.sh <hap|phy> <jobs>
D=/bip8_disk/boyu114/autoexp_runs/data/validation_20261223; cd $(dirname $(readlink -f $0))
sha256sum --quiet -c frozen.sha256 || exit 1
date +%T; $D/bin/validation run base,clone5,uneven,purity06,snv500 $1 $2; date +%T
