#!/bin/bash
exec bash $(dirname $(readlink -f $0))/base_hp.sh "$@"
