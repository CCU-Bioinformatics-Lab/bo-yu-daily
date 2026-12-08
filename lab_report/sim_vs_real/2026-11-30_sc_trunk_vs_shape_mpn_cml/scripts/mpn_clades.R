args<-commandArgs(TRUE); x<-readRDS(args[1])
depth<-function(tr){n<-length(tr$tip.label)+tr$Nnode; d<-rep(NA,n); d[length(tr$tip.label)+1]<-0
  repeat{ok<-FALSE; for(i in seq_len(nrow(tr$edge))){p<-tr$edge[i,1];c<-tr$edge[i,2]; if(!is.na(d[p])&&is.na(d[c])){d[c]<-d[p]+tr$edge.length[i];ok<-TRUE}}; if(!ok)break}; d}
parent<-function(tr,n){i<-which(tr$edge[,2]==n); if(length(i)) tr$edge[i,1] else NA}
desc_tips<-function(tr,node){nt<-length(tr$tip.label);out<-c();st<-node;while(length(st)){n<-st[1];st<-st[-1];if(n<=nt)out<-c(out,n) else st<-c(st,tr$edge[tr$edge[,1]==n,2])};out}
inner<-function(tr,node){nt<-length(tr$tip.label);st<-node;inn<-c();while(length(st)){n<-st[1];st<-st[-1];if(n>nt){inn<-c(inn,n);st<-c(st,tr$edge[tr$edge[,1]==n,2])}};inn}
cat("patient\tage\tdriver\tn_clades(>=2 col)\tlargest_clade_ncol\tn_driver_col\tMRCA_age\ttime_frac\tapprox_mut_frac\tn_genotypes\tfrac_coal_within5y\tmedian_coal_after_MRCA_y\n")
for(p in x){tr<-p$ultratree; a<-p$agedf; d<-depth(tr); age<-max(a$age_at_sample_pcy)
 drv<-if(any(a$driver2=="JAK2")) "JAK2" else "Other"
 tips<-match(a$tip.label[a$driver2==drv],tr$tip.label); isd<-rep(FALSE,length(tr$tip.label)); isd[tips]<-TRUE
 tops<-c(); for(t in tips){n<-t; repeat{pa<-parent(tr,n); if(is.na(pa))break; if(all(isd[desc_tips(tr,pa)])) n<-pa else break}; tops<-c(tops,n)}
 tops<-unique(tops); sizes<-sapply(tops,function(n)length(desc_tips(tr,n))); big<-tops[sizes>=2]
 m<-tops[which.max(sizes)]; inn<-inner(tr,m); ca<-d[inn]-d[m]
 dt<-tr$tip.label[desc_tips(tr,m)]; g<-length(unique(a$driver3[a$tip.label %in% dt]))
 mf<-(50+17*d[m])/(50+17*age)
 cat(p$patient,round(age,1),drv,length(big),max(sizes),length(tips),round(d[m],1),round(d[m]/age,2),round(mf,2),g,round(mean(ca<=5),2),round(median(ca),1),sep="\t");cat("\n")}
