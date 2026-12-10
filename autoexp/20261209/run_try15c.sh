#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_leak; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for cfg in "leak_r0.006 --hp-rho 0.006 --hp-ref-leak 0.023" "leak_r0.012 --hp-rho 0.012 --hp-ref-leak 0.023" "clean2 "; do set -- $cfg; name=$1; shift; X="$*"
  for n in 3 5; do I=$D/conf_$name/c$n; mkdir -p $I
    for s in $(seq 971 990); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 $X --seed $s --out $I/sim$s > /dev/null 2>&1
      python3 -I tools/diplosim_to_haploclone.py $I/sim$s $I/in$s > /dev/null 2>&1; done
    O=$B/run_try15c_auto_${name}_c$n; bash $B/pre.sh $HC $I $O 971 990; python3 $SC $I $O 971 990 $O/score.tsv > $O/score.txt 2>&1
    bash $B/precluster_gated.sh $HC $I $B/run_try15c_gated_${name}_c$n 971 990; done; done
echo try15c done
