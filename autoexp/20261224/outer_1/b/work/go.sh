#!/usr/bin/env bash
cd "$(dirname "$0")"
ls -d run/s*.* | sed "s#^#$PWD/#" | xargs -P4 -I{} /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/bin/v27/bayes {} t1 1 --min-snvs 5
