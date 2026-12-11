#!/bin/bash
# C3 linkage-density sweep: design S_d0 (equal-CCF siblings), 100x, purity 0.7, realistic pairs; SNV density x read length; seeds 701-705.
# No file deletion. Output /bip8_disk/boyu114/autoexp_20261211c_data/c3/c3.tsv
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data/c3; mkdir -p $D
B=/bip8_disk/boyu114/autoexp_20261211c_data/bin/diplosim_main
one() { dens=$1; rl=$2; s=$3; W=$D/w_${dens}_${rl}_$s
  $B --design $C/designs_c2/S_d0.tsv --coverage 100 --min-tumour-purity 0.7 --max-tumour-purity 0.7 --read-length $rl --snvs-per-mb $dens \
     --pair-copy-reads --pair-copy-tree --pair-read-error 0.015 --seed $s --out $W/sim > /dev/null 2>&1 || { echo "simfail $dens $rl $s"; return; }
  python3 /bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py $W/sim $W/in > /dev/null 2>&1 || { echo convfail; return; }
  echo -e "$dens\t$rl\t$s\t$(wc -l < $W/in/pairs.tsv)\t$(python3 $C/c3_link.py $W/in)"; }
export -f one; export C D B
echo -e "dens\tread_len\tseed\tn_pairs\tlinked\tlargest_comp\tacc_sib_comps\tcovered" > $D/c3.tsv
for dens in 5 20 50 100 200; do for rl in 20000 50000 100000; do for s in 701 702 703 704 705; do echo "$dens $rl $s"; done; done; done | xargs -P 20 -L 1 bash -c 'one $0 $1 $2' >> $D/c3.tsv
