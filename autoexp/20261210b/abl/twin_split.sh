#!/bin/bash
# Per-line twin check (20261210b): haploclone pre-clustering on 2000 random balanced sites of the profile sims
# (simbulk/<line>_e05f02_s1-3, line depth and truncal share), same as real_split.sh on the real tables.
D=/bip8_disk/boyu114/autoexp_20261210b_data; W=$D/twin_split; mkdir -p $W; H=$D/bin/haploclone_base
for l in HG008 COLO829 HCC1395 H2009 HCC1937 H1437; do for s in 1 2 3; do echo "$l $s"; done; done | xargs -P 6 -L 1 bash -c '
  python3 /bip8_disk/boyu114/main_work/autoexp/20261210b/abl/table_to_hp.py '$D'/simbulk/$0_e05f02_s$1/diplosim.tsv '$W'/in_$0_$1 2000 $1 > /dev/null
  '$H' run -i '$W'/in_$0_$1/data_hp.tsv -o '$W'/r_$0_$1 -d binomial -b 1 -n 10 --seed 1 > '$W'/r_$0_$1.log 2>&1; echo $0 $1'
