#!/bin/bash
# M1 tuning grid: random subclonal-CN trees (o100) + designs E1 E2 E3 E5 (seeds 101-120); purity 0.7/0.9; 40x/100x (E5 also 200x); L=5 Mb.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; DZ=/bip8_disk/boyu114/main_work/autoexp/20261211b/designs
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py GRID=${GRID:-m1} LMB=${LMB:-5}
FE="T8 T9 L8 L9 S8 S9"
for cov in 40 100; do for p in 0.9 0.7; do
  export COV=$cov
  PAR=30 bash $C/run_g.sh rand_c${cov}_p${p}_o100 100 "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "$FE"
  for e in E1_subclone_gain E2_subclone_cnloh E3_sibling_cnloh_AB E5_clonal_wgd_subclone_loss; do
    DESIGN=$DZ/$e.tsv PAR=30 bash $C/run_g.sh ${e%%_*}_c${cov}_p${p}_o100 100 "--cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "$FE"
  done
done; done
for p in 0.9 0.7; do COV=200 DESIGN=$DZ/E5_clonal_wgd_subclone_loss.tsv PAR=30 bash $C/run_g.sh E5_c200_p${p}_o100 100 "--cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "$FE"; done
