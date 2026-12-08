args<-commandArgs(TRUE); x<-readRDS(args[1])
suppressWarnings(have_ape<-requireNamespace("ape",quietly=TRUE)); cat("ape:",have_ape,"\n")
depth<-function(tr){ # node depth from root
  n<-length(tr$tip.label)+tr$Nnode; d<-rep(NA,n); root<-length(tr$tip.label)+1; d[root]<-0
  ord<-order(match(tr$edge[,1],tr$edge[,1])) 
  repeat{ok<-FALSE; for(i in seq_len(nrow(tr$edge))){p<-tr$edge[i,1];c<-tr$edge[i,2]; if(!is.na(d[p])&&is.na(d[c])){d[c]<-d[p]+tr$edge.length[i];ok<-TRUE}}; if(!ok)break}
  d}
anc<-function(tr,node){a<-c();repeat{i<-which(tr$edge[,2]==node);if(!length(i))break;node<-tr$edge[i,1];a<-c(a,node)};a}
mrca<-function(tr,tips){ids<-match(tips,tr$tip.label); if(length(ids)==1) return(ids); A<-lapply(ids,function(i)c(i,anc(tr,i))); Reduce(intersect,A)[1]}
desc_tips<-function(tr,node){nt<-length(tr$tip.label);out<-c();st<-node;while(length(st)){n<-st[1];st<-st[-1];if(n<=nt)out<-c(out,n) else st<-c(st,tr$edge[tr$edge[,1]==n,2])};out}
cat("patient\tn_col\tn_mut\tage\tmut_monophyletic\tMRCA_age\ttime_trunk_frac\tn_genotypes_in_clade\tn_coal_in_clade\tfrac_coal_within5y\tmedian_coal_after_MRCA_y\tn_children_MRCA\n")
for(p in x){tr<-p$ultratree; a<-p$agedf; d<-depth(tr)
 mut<-a$tip.label[a$driver2!="WT"]; age<-max(a$age_at_sample_pcy)
 m<-mrca(tr,mut); dt<-desc_tips(tr,m); mono<-length(dt)==length(mut)
 # internal nodes in clade
 nt<-length(tr$tip.label); st<-m; inn<-c(); while(length(st)){n<-st[1];st<-st[-1]; if(n>nt){inn<-c(inn,n);st<-c(st,tr$edge[tr$edge[,1]==n,2])}}
 ca<-d[inn]-d[m]; nch<-sum(tr$edge[,1]==m)
 g<-length(unique(a$driver3[a$driver2!="WT"]))
 cat(p$patient,nrow(a),length(mut),round(age,1),mono,round(d[m],1),round(d[m]/age,2),g,length(inn),round(mean(ca<=5),2),round(median(ca),1),nch,sep="\t");cat("\n")}
