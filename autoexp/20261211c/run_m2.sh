#!/bin/bash
# M2 (holdout seeds 301-320): does adding depth to short-read-like input (S9: SR cncall CN, no HP) catch up with long read (L8: LR CN + HP)?
# designs E1 E2 E3 E5 + random with mutation loss; purity 0.7/0.9; depth 60/100/150/200/300 (E5 only 100/200/300).
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; DZ=/bip8_disk/boyu114/main_work/autoexp/20261211b/designs
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py GRID=m2 LMB=5
for cov in 100 200 60 150 300; do for p in 0.9 0.7; do
  export COV=$cov
  for e in E2_subclone_cnloh E3_sibling_cnloh_AB E1_subclone_gain E5_clonal_wgd_subclone_loss; do
    case $e in E5*) [ $cov = 60 ] || [ $cov = 150 ] && continue ;; esac
    DESIGN=$DZ/$e.tsv PAR=30 bash $C/run_g.sh ${e%%_*}_c${cov}_p${p}_o300 300 "--cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "L8 S9 T8 L9"
  done
  PAR=30 bash $C/run_g.sh randml_c${cov}_p${p}_o300 300 "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --prop-mutloss-positions 0.05 --cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "L8 S9 T8 L9"
done; done
