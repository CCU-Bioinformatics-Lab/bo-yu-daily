#!/bin/bash
# C2 identifiability grid: designs_c2/S_d{0,0.03,0.06,0.1} x depth {100,300,1000} x density {5,20} x seeds 701-720, purity 0.7,
# realistic pairs. Per tree: diplosim -> convert4 -> H8/H9 (haploclone --precluster-segstate, HP / no HP) -> c2_eval.py.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data/c2; mkdir -p $D
B=/bip8_disk/boyu114/autoexp_20261211c_data/bin/diplosim_main; HS=/bip8_disk/boyu114/autoexp_20261211c_data/bin/haploclone_segstate
one() { d=$1; cov=$2; dens=$3; s=$4; W=$D/w_${d}_${cov}_${dens}_$s; mkdir -p $W
  $B --design $C/designs_c2/S_d$d.tsv --coverage $cov --min-tumour-purity 0.7 --max-tumour-purity 0.7 --read-length 20000 --snvs-per-mb $dens \
     --pair-copy-reads --pair-copy-tree --pair-read-error 0.015 --seed $s --out $W/sim > /dev/null 2>&1 || { echo "simfail $d $cov $dens $s"; return; }
  python3 /bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py $W/sim $W/in > /dev/null 2>&1 || { echo "convfail"; return; }
  python3 /bip8_disk/boyu114/main_work/autoexp/20261211/nohp.py $W/in/data_hp.tsv $W/nohp.tsv
  RAYON_NUM_THREADS=1 $HS run -i $W/in/data_hp.tsv --precluster-segstate -o $W/h8 -d binomial -b 10 -n 10 --num-chains 1 --seed 1 > /dev/null 2>&1
  RAYON_NUM_THREADS=1 $HS run -i $W/nohp.tsv --precluster-segstate -o $W/h9 -d binomial -b 10 -n 10 --num-chains 1 --seed 1 > /dev/null 2>&1
  echo -e "$d\t$cov\t$dens\t$s\t$(python3 $C/c2_eval.py $W/in $W/h8.precluster.tsv $W/h9.precluster.tsv)"
  }   # no deletion (not permitted in this session); intermediates kept under $D for the user to remove
export -f one; export C D B HS OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo -e "delta\tcov\tdens\tseed\tsep_h8\tsep_h9\tcross_pairs\tcross_sib\twithin_pairs\twithin_sib\te\tp\tdetect" > $D/c2.tsv
for d in 0 0.03 0.06 0.1; do for cov in 100 300 1000; do for dens in 5 20; do for s in $(seq 701 720); do echo "$d $cov $dens $s"; done; done; done; done \
  | xargs -P 30 -L 1 bash -c 'one $0 $1 $2 $3' >> $D/c2.tsv
