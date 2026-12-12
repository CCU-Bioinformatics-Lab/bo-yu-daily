#!/bin/bash
# P2 (2026-12-12 after the run): mclust8p (Q8 + read-pair term) on the regenerated grid; P8 = error-free pairs,
# P8e = pairs re-simulated with --pair-read-error 0.008 (other outputs identical: own RNG stream). Layout for score_cl.py.
set -u
D=/bip8_disk/boyu114/pairs_cov_20261212_data; C=/bip8_disk/boyu114/main_work/autoexp/20261212
CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py; B=$D/bin/diplosim_main
export D C CONV B OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
one() {
  cov=$1; p=$2; off=$3; s=$4; q=0.$(( s*7919%81 + 10 ))
  W=$D/grid/e_c${cov}_p${p}_o$off; I=$W/in$s
  if [ ! -s $I/pairs_e.tsv ]; then
    $B --design $D/designs/R_$s.tsv --coverage $cov --prop-snv-before-gain $q --cn-contiguous --constant-multiplicity false --read-length 20000 --snvs-per-mb 5 --min-tumour-purity $p --max-tumour-purity $p --pair-read-error 0.008 --seed $s --out $W/sim/e$s > /dev/null 2>&1
    python3 $CONV $W/sim/e$s $W/rawe$s > /dev/null 2>&1 && cp $W/rawe$s/pairs.tsv $I/pairs_e.tsv; rm -rf $W/sim/e$s $W/rawe$s
  fi
  for F in Q8 P8 P8e; do mkdir -p $W/$F/clusters; done
  ln -sfn . $W/in 2>/dev/null
  ln -sf $I/Q8.tsv $W/Q8/clusters/clusters_s$s.tsv
  [ -s $W/P8/clusters/clusters_s$s.tsv ] || PAIR=$I/pairs.tsv QUOTA=1 python3 $C/mclust8p.py $I/data_hp.tsv $W/P8/clusters/clusters_s$s.tsv > $I/P8.log 2>&1
  [ -s $W/P8e/clusters/clusters_s$s.tsv ] || PAIR=$I/pairs_e.tsv QUOTA=1 python3 $C/mclust8p.py $I/data_hp.tsv $W/P8e/clusters/clusters_s$s.tsv > $I/P8e.log 2>&1
}
export -f one
for off in 1000 1100 1200; do for cov in 100 40; do for p in 0.7 0.9; do for i in $(seq 1 20); do echo $cov $p $off $((off+i)); done; done; done; done | xargs -P 50 -n 4 bash -c 'one "$@"' _
echo done
