#!/bin/bash
# RD with read pairs v6 (= v5; env RL read length, RLTAG cell-name tag). v5 (= v4 with runner v7). v4 (= v3; env FEATS). v3 (= v2 using deletion-free runner v5 / m1_cl2.sh). v2 (= run_rdp.sh; env PAIRX extra diplosim pair flags, PTAG cell-name tag, COVP coverage): designs_r seeds OFF+1..+20, read length 20 kb, SNV density DENS per Mb; 100x; purity 0.9/0.7.
# Features: TC (true clusters) and KTCp (same, tree with C4 pairs); L8s and KL8sp; S9s. Uses runner v4.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; OFF=${OFF:-400}
export EXTCL="bash $C/m1_cl2.sh \$1 \$2 \$3" CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py GRID=rdp LMB=5
for dens in ${DENSS:-5 20}; do for p in 0.9 0.7; do
  COV=${COVP:-100} DESIGN=$C/designs_r/R_SEED.tsv PAR=30 bash $C/run_g7.sh RDp${dens}${PTAG:-}${RLTAG:-}_c${COVP:-100}_p${p}_o$OFF $OFF "--cn-contiguous --constant-multiplicity false --read-length ${RL:-20000} --snvs-per-mb $dens ${PAIRX:-} --min-tumour-purity $p --max-tumour-purity $p" "${FEATS:-TC KTCp L8s KL8sp S9s}"
done; done
