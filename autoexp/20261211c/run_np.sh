#!/bin/bash
# T6: joint clustering+tree in haploclone (--no-precluster: every SNV is a data point), with / without the C4 pair term.
# RD pair holdout o500 (density 5/20, 100x). Scores one-to-one (cluster = MAP clone_id) and exact tree (t3_tree3 NOCONS -> hc_ok).
# No file deletion. Output /bip8_disk/boyu114/autoexp_20261211c_data/np/np.tsv
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; O=$D/np; mkdir -p $O
H=$D/bin/haploclone_segstate
one() { W=$1; s=$2; P=$3; c=$(basename $W); I=$W/in/in$s; R=$O/${c}_s${s}_$P; mkdir -p $R
  PX=""; [ $P = p ] && PX="--pairs $I/pairs.tsv --hp-data $I/data_hp_seg.tsv --segments $I/segments_cn.tsv"
  RAYON_NUM_THREADS=1 $H run -i $I/data.tsv --no-precluster $PX -o $R/r -d binomial -b 500 -n 1500 --num-chains 2 --seed 1 > $R/log 2>&1
  $H map -i $R/r -o $R/map.tsv -t $R/map.nwk >> $R/log 2>&1
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; print "mutation_id\tsample_id\tcluster_id"; next}{print $h["mutation_id"]"\tS1\t"$h["clone_id"]}' $R/map.tsv > $R/clusters.tsv
  o=$(python3 -c "
import sys; sys.argv=['x']; exec(open('$C/summ.py').read().split('feats = sys.argv')[0]); print(int(one2one('$I','$R/clusters.tsv')))")
  t=$(NOCONS=1 python3 $C/t3_tree3.py $I/data_hp.tsv $R/clusters.tsv $I HP $s $R/map.tsv $R/map.nwk 2>/dev/null | cut -f10)
  echo -e "$c\t$s\t$P\t$o\t$t\t$(cut -f2 $R/clusters.tsv | tail -n +2 | sort -u | wc -l)"; }
export -f one; export C D O H
for W in $D/rdp/RDp5r_c100_*_o500 $D/rdp/RDp20r_c100_*_o500; do for s in $(seq 501 520); do for P in n p; do echo "$W $s $P"; done; done; done | xargs -P 30 -L 1 bash -c 'one $0 $1 $2' > $O/np.tsv
