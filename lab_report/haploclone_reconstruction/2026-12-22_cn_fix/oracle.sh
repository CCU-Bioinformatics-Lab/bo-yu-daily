#!/bin/bash
# true clusters given (artefact SNVs removed), joint model finds the tree; same as autoexp 20261221 arms/oracle_model_m1.sh
I=$1 O=$2 PL=$3 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_jcn_m1 H=/bip8_disk/boyu114/main_work/autoexp/20261221/arms
awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1 && c[$1]!="0"' $I/truth.tsv $I/data_hp.tsv > $O/a1.tsv
awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{print "mutation_id\tcluster_id";next} {print $1"\t"c[$1]}' $I/truth.tsv $O/a1.tsv > $O/labels.tsv
G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
$B $G run -i $O/a1.tsv -o $O/run --precluster-joint --joint-cn --joint-cn-sub-m1 --joint-errors $PL --joint-fixed-labels $O/labels.tsv --own-hp-counts -d binomial -b 10 -n 10 --num-chains 1 --seed 1 \
 && python3 -I $H/jt2map.py $O/run $O
