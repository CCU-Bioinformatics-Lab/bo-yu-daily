#!/bin/bash
# A13: A8b with an artefact pre-filter: keep only SNVs phased to one HP with alt reads on that HP only (artefacts: 50% alt on both HPs, 15% unphased; real SNVs 5.5%, 0.3%)
# No artefact component. Writes haploclone's tree ($O) and the joint model's own tree ($O/model).
I=$1 O=$2 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_jcn_mean2 H=$(dirname $(readlink -f $0))
s=$(echo $I | grep -o '/s[0-9]*/' | tr -d '/s'); PL=$(awk -F'\t' -v s=$s '$2==s{print $NF}' $H/../sets/*.tsv | tr -d '\r' | head -1)
python3 -I $H/add_cnm.py $I/data_hp.tsv $(dirname $I)/work/sim/diplosim.tsv $O/data_cnm.tsv || exit 1
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0; w=($h=="HP1")?$y:($h=="HP2")?$x:1} v>=1 && w==0' $O/data_cnm.tsv > $O/a1.tsv
G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
$B $G run -i $O/a1.tsv -o $O/run --precluster-joint --joint-cn --joint-cn-sub-m1 --joint-cn-mean --joint-errors $PL ${JOPT-} --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 \
 && [ -s $O/run.joint_tree.tsv ] && $B $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk && mkdir -p $O/model && python3 -I $H/jt2map.py $O/run $O/model
