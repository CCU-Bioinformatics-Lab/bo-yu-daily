#!/bin/bash
# M1b: random subclonal-CN trees WITH mutation loss (--prop-mutloss-positions 0.05; SURPRISES 1), o100 tuning; 40x/100x; purity 0.9/0.7.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py GRID=${GRID:-m1} LMB=${LMB:-5}
for cov in 100 40; do for p in 0.9 0.7; do
  export COV=$cov
  PAR=20 bash $C/run_g.sh randml_c${cov}_p${p}_o100 100 "--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --prop-mutloss-positions 0.05 --cn-contiguous --min-tumour-purity $p --max-tumour-purity $p" "T8 T9 L8 L9 S8 S9"
done; done
