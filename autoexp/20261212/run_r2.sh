#!/bin/bash
# R2 (merge phi values < 0.08 before anchoring; otherwise = R1): restart method (restart/ccfmix2.py mode=anch2 dir=3 boot=40, unchanged) on holdout o1100/o1200, plus seg_phi noise SD 0.03/0.05
# (per segment; noisy inputs in <cell>/in_n<SD>/). Baseline Q8 is re-run on the noisy inputs too. Outputs under data dir restart_r1/.
C=/bip8_disk/boyu114/main_work/autoexp/20261212; B=/bip8_disk/boyu114/autoexp_20261212_data; export OMP_NUM_THREADS=1
for o in ${OFFS:-1100 1200}; do for c in e_c100_p0.7 e_c100_p0.9 e_c40_p0.7 e_c40_p0.9; do for n in 0 0.03 0.05; do
  W=$B/restart_r1/${c}_o$o/n$n; mkdir -p $W
  if [ $n = 0 ]; then [ -e $W/in ] || ln -s $B/grid/${c}_o$o/in $W/in
  else for s in $(seq $((o+1)) $((o+20))); do [ -s $W/in/in$s/data_hp.tsv ] || python3 $C/phinoise.py $B/grid/${c}_o$o/in/in$s $W/in/in$s $n $s; done; fi
  mkdir -p $W/R2/clusters $W/R/clusters $W/Q8/clusters
  for s in $(seq $((o+1)) $((o+20))); do
    echo "[ -s $W/R2/clusters/clusters_s$s.tsv ] || python3 $C/restart/ccfmix2.py $W/in/in$s $W/R2/clusters/clusters_s$s.tsv mode=anch2 dir=3 boot=40 merge=0.08 2>/dev/null"
    echo "[ -s $W/Q8/clusters/clusters_s$s.tsv ] || QUOTA=1 python3 $C/mclust8q.py $W/in/in$s/data_hp.tsv $W/Q8/clusters/clusters_s$s.tsv 2>/dev/null"
  done
done; done; done | xargs -P ${PAR:-40} -I{} bash -c "{}"
echo r2_done
