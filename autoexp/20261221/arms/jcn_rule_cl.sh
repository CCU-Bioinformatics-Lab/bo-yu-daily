#!/bin/bash
# A12b: A12a + read-proof rule (>=2 reads 10, >=2 reads 01, no 11 -> different clusters; K raised to the fewest that allow it); A8b + 1-copy pair model for pairs with mean own-HP copies within 0.5 of 1 (subclonal CN sites mostly 1 copy)
# No artefact component. Writes haploclone's tree ($O) and the joint model's own tree ($O/model).
I=$1 O=$2 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_jcn_rule H=$(dirname $(readlink -f $0))
s=$(echo $I | grep -o '/s[0-9]*/' | tr -d '/s'); PL=$(awk -F'\t' -v s=$s '$2==s{print $NF}' $H/../sets/*.tsv | tr -d '\r' | head -1)
python3 -I $H/add_cnm.py $I/data_hp.tsv $(dirname $I)/work/sim/diplosim.tsv $O/data_cnm.tsv || exit 1
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1' $O/data_cnm.tsv > $O/a1.tsv
G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
$B $G run -i $O/a1.tsv -o $O/run --precluster-joint --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-pair-kf-tol 0.5 --precluster-joint-rule --joint-rule-min-reads 2 --joint-errors $PL ${JOPT-} --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 \
 && [ -s $O/run.joint_tree.tsv ] && $B $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk && mkdir -p $O/model && python3 -I $H/jt2map.py $O/run $O/model
