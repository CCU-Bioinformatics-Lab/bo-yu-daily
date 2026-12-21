#!/bin/bash
# oracle_model with bulk-mean CN (A8 upper bound)
I=$1 O=$2 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_jcn_mean2 H=$(dirname $(readlink -f $0))
s=$(echo $I | grep -o '/s[0-9]*/' | tr -d '/s'); PL=$(awk -F'\t' -v s=$s '$2==s{print $NF}' $H/../sets/*.tsv | tr -d '\r' | head -1)
python3 -I $H/add_cnm.py $I/data_hp.tsv $(dirname $I)/work/sim/diplosim.tsv $O/data_cnm.tsv && awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1 && c[$1]!="0"' $I/truth.tsv $O/data_cnm.tsv > $O/a1.tsv
awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{print "mutation_id\tcluster_id";next} {print $1"\t"c[$1]}' $I/truth.tsv $O/a1.tsv > $O/labels.tsv
G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
$B $G run -i $O/a1.tsv -o $O/run --precluster-joint --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-errors $PL --joint-fixed-labels $O/labels.tsv --own-hp-counts -d binomial -b 10 -n 10 --num-chains 1 --seed 1 \
 && python3 -I $H/jt2map.py $O/run $O
