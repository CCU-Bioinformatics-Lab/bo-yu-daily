#!/bin/bash
# M1c (SURPRISES 4): conservative inheritance -- each subclone gets a NEW shift with prob 0.5, else inherits parent's exactly.
# PacBio measured params (SC 0.03 SR 0.077 SS 0.038). Tuning + holdout. Feature dir renamed M8q_pbc.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; export EXTCL='bash '$C'/cl.sh $1 $2 $3 $4'
G=/bip8_disk/boyu114/autoexp_20261212_data/grid
for OFF in 1100 1200 1000; do for cfg in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do W=$G/${cfg}_o$OFF
  [ -d $W/M8q_pbc ] && mv $W/M8q_pbc $W/M8q
  MPN=0.5 MSC=0.03 MSR=0.077 MSS=0.038 PAR=${PAR:-30} bash $C/run_cl2.sh ${cfg}_o$OFF $OFF "" "Q8 M8q"
  mv $W/M8q $W/M8q_pbc
done; echo "done_off $OFF"; done
