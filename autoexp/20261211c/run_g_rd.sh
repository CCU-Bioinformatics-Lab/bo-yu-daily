#!/bin/bash
# RD grid: random segment-level designs (gen_design.py; SURPRISES 4), --constant-multiplicity false, --cn-contiguous.
# seeds OFF+1..OFF+20 (designs_r/R_<seed>.tsv; generated here if missing; <=OFF+10: 3 clones, else 5). Features keep MAP trees.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; OFF=${OFF:-400}
for s in $(seq $((OFF+1)) $((OFF+20))); do n=3; [ $s -gt $((OFF+10)) ] && n=5; [ -s $C/designs_r/R_$s.tsv ] || python3 $C/gen_design.py $s $n $C/designs_r/R_$s.tsv; done
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py GRID=rd LMB=5
for cov in ${COVS:-100 40}; do for p in 0.9 0.7; do
  COV=$cov DESIGN=$C/designs_r/R_SEED.tsv PAR=30 bash $C/run_g3.sh RD_c${cov}_p${p}_o$OFF $OFF "--cn-contiguous --constant-multiplicity false --min-tumour-purity $p --max-tumour-purity $p" "${FEATS:-TC T8s L8s S9s T9s F0b}"
done; done
