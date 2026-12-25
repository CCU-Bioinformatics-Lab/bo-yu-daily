BEGIN{FS="\t";while((getline<H)>0){m=split($3,p,",");s=","$3",";if($3=="")l="none";else if(m==8)l="all8";else if(m>=6&&s!~/,3E4,/)l="no-3E4";else if(m==7)l="no-one-other";else l="other";L[$1]=l}
 while((getline<(D"/ontc/h0/clusters.tsv"))>0)oc[$1]=$2}
 FNR>1&&($1 in L){for(q=0;q<2;q++){k=q?(L[$1]" ONTcluster"oc[$1]):L[$1];if(q&&L[$1]!="all8"&&L[$1]!="no-3E4")continue;N[k]++;a[k]+=$14;b[k]+=$15;c[k]+=$16;A[k]+=$10;R[k]+=$11;if($16>0)z[k]++}}
 END{for(k in N){t=a[k]+b[k]+c[k];if(t<20)continue;printf "%-24s SNVs %d  pairs 11/10/00 %d/%d/%d  10: %.4f  00: %.4f (SNVs with a 00 pair %d)  all-read miss %.4f\n",k,N[k],a[k],b[k],c[k],b[k]/t,c[k]/t,z[k],R[k]/(A[k]+R[k])}}
