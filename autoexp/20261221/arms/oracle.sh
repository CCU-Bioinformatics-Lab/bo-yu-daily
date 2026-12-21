#!/bin/bash
# positive control: true clone labels as clusters (artefact SNVs removed), haploclone ordering with own-HP counts off (total counts), CN from segments
I=$1 O=$2 B=/bip8_disk/boyu114/autoexp_20261221_data/bin/haploclone_joint_purity
awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i;if($i=="alt_counts")a=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:$a} v>=1 && c[$1]!="0"' $I/truth.tsv $I/data_hp.tsv > $O/a1.tsv
awk -F'\t' 'NR==FNR{if(FNR>1)c[$1]=$2;next} FNR==1{print "mutation_id\tsample_id\tcluster_id";next} {print $1"\t"$2"\t"c[$1]}' $I/truth.tsv $O/a1.tsv > $O/clusters.tsv
$B --pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv run -i $O/a1.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 \
 && $B --pairs $I/pairs.tsv --hp-data $O/a1.tsv --segments $I/segments.tsv map -i $O/run -o $O/map.tsv -t $O/tree.nwk
