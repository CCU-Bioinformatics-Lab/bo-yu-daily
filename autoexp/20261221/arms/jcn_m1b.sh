#!/bin/bash
# jcn + --joint-cn-sub-m1 (bootstrap null fixed to m = 1 below the trunk); joint clustering with CN + platform errors + artefact component (haploclone joint-cn-20261221 011baea), haploclone ordering (own-HP counts, pair weight 1).
# Also writes the joint model's own tree as $O/model/ (map.tsv, tree.nwk). Platform is known to the user (ONT / HiFi); read from the set file.
I=$1 O=$2 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_jcn_m1b H=$(dirname $(readlink -f $0))
s=$(echo $I | grep -o '/s[0-9]*/' | tr -d '/s'); PL=$(awk -F'\t' -v s=$s '$2==s{print $NF}' $H/../sets/*.tsv | tr -d '\r' | head -1)
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1' $I/data_hp.tsv > $O/a1.tsv
G="--pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv"
$B $G run -i $O/a1.tsv -o $O/run --precluster-joint --joint-cn --joint-cn-sub-m1 --joint-errors $PL ${JOPT---joint-artefact} --own-hp-counts -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 \
 && $B $G map -i $O/run -o $O/map.tsv -t $O/tree.nwk && mkdir -p $O/model && python3 -I $H/jt2map.py $O/run $O/model
