set -e
cd /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work
run() { sed "s#^#/bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run/$1/#" seeds.txt | xargs -P 4 -I{} /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/bin/v27/bayes {} t 1 --min-snvs 5 > run/$1.log; }
./thin /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/dev.d160 seeds.txt /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run u40; run u40
for a in c r u80; do ./thin /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/dev.d160 seeds.txt /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run $a; run $a; ./tally /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/dev.d160 seeds.txt /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run u40 c r u80; done
./thin /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/dev.d160 seeds.txt /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run full; run full
./tally /bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/dev.d160 seeds.txt /bip8_disk/boyu114/main_work/autoexp/20261224/outer_1/a/work/run u40 u80 r c full
