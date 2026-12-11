#!/bin/bash
# Surprise 6 probe: unphased fraction sweep (0, 0.05, 0.1, 0.2, 0.3, 0.5) on holdout E3/E2 100x cells (inputs reused).
# LR cncall CN -> phase_block.py F -> mclust8s. No deletion; work files in unph_work/. Output unph.tsv (cell seed F one2one).
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; X=$D/unph_work; mkdir -p $X
one() { W=$1; s=$2; F=$3; c=$(basename $W); T=$X/${c}_$s; [ -s $T.lr.tsv ] || python3 $C/cncall.py $W/in/in$s/data_hp.tsv $T.lr.tsv LR 100 5 $((100000+s))
  python3 /bip8_disk/boyu114/main_work/autoexp/20261211/phase_block.py $F $T.lr.tsv $T.u$F.tsv && python3 $C/mclust8s.py $T.u$F.tsv $T.c$F.tsv 2>/dev/null
  echo -e "$c\t$s\t$F\t$(python3 -c "
import sys; sys.argv=['x']; exec(open('$C/summ.py').read().split('feats = sys.argv')[0]); print(int(one2one('$W/in/in$s','$T.c$F.tsv')))")"; }
export -f one; export C X
for W in $D/m2/E3_c100_* $D/m2/E2_c100_* $D/m2/E3_c60_*; do for s in $(seq 301 320); do for F in 0 0.05 0.1 0.2 0.3 0.5; do echo "$W $s $F"; done; done; done | xargs -P 30 -L 1 bash -c 'one $0 $1 $2' > $D/unph.tsv
