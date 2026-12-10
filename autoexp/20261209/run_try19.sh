#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main
for g in "leak_r0.006/c3 l06c3 951 970" "leak_r0.006/c5 l06c5 951 970" "leak_r0.012/c3 l12c3 951 970" "leak_r0.012/c5 l12c5 951 970" "conf_leak_r0.006/c3 cl06c3 971 990" "conf_leak_r0.006/c5 cl06c5 971 990" "conf_leak_r0.012/c3 cl12c3 971 990" "conf_leak_r0.012/c5 cl12c5 971 990" "conf_clean2/c3 cc3 971 990" "conf_clean2/c5 cc5 971 990"; do set -- $g
  bash $B/precluster_gated20.sh $HC $D/$1 $B/run_try19_$2 $3 $4; done
echo try19 done
