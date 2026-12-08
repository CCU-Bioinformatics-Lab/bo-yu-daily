suppressMessages(library(MutationalPatterns))
m<-read.delim('spectra.tsv',row.names=1,check.names=FALSE); m<-as.matrix(m)
s<-get_known_signatures()
rownames(s)<-rownames(m); print(rownames(m)[order(-s[,"SBS1"])[1:4]])
g<-c('truncal','shared_branch','shared_lost','private')
cs<-cos_sim_matrix(m[,g],s[,c('SBS1','SBS2','SBS5','SBS13','SBS31','SBS35','SBS40','SBS18','SBS3','SBS17b','SBS8')])
print(round(cs,3))
f<-fit_to_signatures_strict(m[,g],s,max_delta=0.004)
cf<-f$fit_res$contribution; cf<-cf[rowSums(cf)>0,,drop=FALSE]
print(round(sweep(cf,2,colSums(cf),'/'),3))
print(round(diag(cos_sim_matrix(m[,g],f$fit_res$reconstructed)),3))
# targeted fit with fixed set
sel<-c('SBS1','SBS2','SBS5','SBS13','SBS31','SBS35','SBS18','SBS40')
f2<-fit_to_signatures(m[,g],s[,sel]); cc<-f2$contribution
print(round(sweep(cc,2,colSums(cc),'/'),3)); print(round(diag(cos_sim_matrix(m[,g],f2$reconstructed)),3))
# bootstrap for SBS31/35 in truncal
set.seed(1); b<-fit_to_signatures_bootstrapped(m[,'truncal',drop=FALSE],s[,sel],n_boots=200,method='regular')
print(round(apply(sweep(b,1,rowSums(b),'/'),2,quantile,c(.025,.5,.975)),3))
