#!/bin/bash
# M1 tuning (o1000, 4 cells): methylation shift SD MSC in {0.02, 0.045, 0.09}; features M8q (and M8x control at 0.045). Q8 is the parent.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; export EXTCL='bash '$C'/cl.sh $1 $2 $3 $4'
G=/bip8_disk/boyu114/autoexp_20261212_data/grid
for msc in 0.045 0.02 0.09; do for cfg in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do
  W=$G/${cfg}_o1000; for F in M8q M8x; do [ -d $W/${F}_$msc ] && mv $W/${F}_$msc $W/$F; done
  FE="M8q"; [ $msc = 0.045 ] && FE="M8q M8x"
  MSC=$msc PAR=${PAR:-30} bash $C/run_cl2.sh ${cfg}_o1000 1000 "" "Q8 $FE"
  for F in M8q M8x; do [ -d $W/$F ] && mv $W/$F $W/${F}_$msc; done
done; done
