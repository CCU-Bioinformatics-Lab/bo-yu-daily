#!/bin/bash
# s17 failed at density 25 (duplicate CHR/POS); redo with diplosim seed 1017 (same design).
G=/bip8_disk/boyu114/main_work/autoexp/20261212b/g1/run_grid.sh
for x in "c20d25 20000 25 40" "c50d25 50000 25 40" "c100d25 100000 25 40" "c20d25x100 20000 25 100"; do
  set -- $x
  sed -e 's/^SEEDS=.*/SEEDS="17"/' -e 's/--seed \$s --out/--seed 1017 --out/' $G > /tmp/claude-1024/s/788952934963/scratchpad/g1_17.sh
  bash /tmp/claude-1024/s/788952934963/scratchpad/g1_17.sh $1 $2 $3 $4
done
echo done
