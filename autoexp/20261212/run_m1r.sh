#!/bin/bash
# M1r: measured HG008 parameters (verify_meth). PB: SC 0.03 SR 0.077 SS 0.038; ONT: SC 0.048 SR 0.11 SS 0.075. o1000 tuning, 4 cells.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; export EXTCL='bash '$C'/cl.sh $1 $2 $3 $4'
G=/bip8_disk/boyu114/autoexp_20261212_data/grid; OFF=${OFF:-1000}
for set in "pb 0.03 0.077 0.038" "ont 0.048 0.11 0.075"; do read nm sc sr ss <<< "$set"
  for cfg in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do W=$G/${cfg}_o$OFF
    [ -d $W/M8q_$nm ] && mv $W/M8q_$nm $W/M8q
    MSC=$sc MSR=$sr MSS=$ss PAR=${PAR:-30} bash $C/run_cl2.sh ${cfg}_o$OFF $OFF "" "Q8 M8q"
    mv $W/M8q $W/M8q_$nm
  done; done
