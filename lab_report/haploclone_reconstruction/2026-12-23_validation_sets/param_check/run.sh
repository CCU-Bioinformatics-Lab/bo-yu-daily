#!/bin/bash
# As run on 2026-12-23: 300 diplosim trees per setting; part 1 simulates, part 2 summarises (gap = smallest CCF gap, trunk included).
B=/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222/bin/diplosim_af; O=/tmp/claude-1024/s/014075007456/scratchpad/treecheck; mkdir -p $O; cd $O
base="--n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1"
run() { n=$1; shift; for s in $(seq 1 300); do echo "$n $s $*"; done; }
{ run base $base; run depth60 ${base/--coverage 40/--coverage 60}; run pur06 --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 0.6 --max-tumour-purity 0.6; run snv500 ${base/--n-snv 1000/--n-snv 500}; run clone5 ${base/--n-clones 3/--n-clones 5}; run trunk03 $base --prop-truncal-snvs 0.3; run trunk07 $base --prop-truncal-snvs 0.7; run alpha05 $base --clone-alpha 0.5; run alpha3 $base --clone-alpha 3; run recursive $base --topology recursive; } > jobs.txt
time xargs -P 20 -L 1 bash -c 'n=$0; s=$1; shift 1; '"$B"' "${@:1}" --seed $s --out '"$O"'/$n/$s >/dev/null 2>&1 || echo fail $n $s' < jobs.txt | sort | uniq -c | head
ls base/1; head -4 base/1/*treeedges.tsv base/1/*cloneprops.tsv

cd /tmp/claude-1024/s/014075007456/scratchpad/treecheck
for n in base depth60 pur06 snv500 trunk03 trunk07 alpha05 alpha3 clone5 recursive; do for s in $(seq 1 300); do d=$n/$s; [ -s $d/diplosim_cloneprops.tsv ] || continue; awk -v s=$s -F'\t' '
FNR==1{next}
FILENAME~/treeedges/{par[$2]=$1; snv[$2]=$5; kids[$1]++; next}
{p[$2]=$3; if($4=="Yes")root=$2}
END{pur=1-p[root]; for(c in p)if(c!=root){x=c; g=0; while(x!=root&&g++<20){sum[x]+=p[c]; x=par[x]}}
 k=0; br=0; for(c in kids)if(c!=root&&kids[c]>1)br=1;
 for(c in sum){cc[++k]=sum[c]/pur; if(par[c]!=root){m=(m==""||snv[c]<m)?snv[c]:m}}
 for(i=2;i<=k;i++)for(j=i;j>1&&cc[j]>cc[j-1];j--){t=cc[j];cc[j]=cc[j-1];cc[j-1]=t}
 gap=9; for(i=2;i<=k;i++)if(cc[i-1]-cc[i]<gap)gap=cc[i-1]-cc[i];
 sig=br; for(i=1;i<=k;i++)sig=sig sprintf(" %.3f",cc[i]);
 print s"\t"br"\t"gap"\t"m"\t"cc[k]"\t"sig}' $d/diplosim_treeedges.tsv $d/diplosim_cloneprops.tsv; done > $n.txt; done
for n in base depth60 pur06 snv500 trunk03 trunk07 alpha05 alpha3 clone5 recursive; do awk -F'\t' -v n=$n 'NR==FNR{b[$1]=$6;next}{N++; same+=(b[$1]==$6); br+=$2; close_+=($3<0.1); low+=($5<0.1); m[N]=$4}END{asort(m); printf "%-10s n=%d  same tree+CCF as base %.0f%%  branching %.0f%%  some CCF gap<0.10 %.0f%%  smallest clone CCF<0.10 %.0f%%  fewest SNVs in a subclone median %d\n",n,N,100*same/N,100*br/N,100*close_/N,100*low/N,m[int((N+1)/2)]}' base.txt $n.txt; done
