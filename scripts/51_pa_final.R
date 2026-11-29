# Final PA metric reconciliation: preserve the established AUC estimand.
dir.create("results/pa_final",recursive=TRUE,showWarnings=FALSE)
a<-read.csv("inputs/pa/fold_metrics.csv")
regions<-c("AWT","CAN","NSW","NZ","SA","SWI")
keys<-c("region","group","species","fold","model")
b<-do.call(rbind,lapply(regions,function(r){d<-read.csv(file.path("inputs/secondary",paste0("pa-secondary-",r),"metrics.csv"));stopifnot(all(d$region==r));d}))
stopifnot(nrow(b)==1760,all(b$success),!anyDuplicated(b[keys]),!anyDuplicated(a[keys]))
j<-merge(a,b,by=keys,suffixes=c(".old",".new"),all.x=TRUE,sort=FALSE)
ridge<-startsWith(j$model,"ridge_")
stopifnot(sum(ridge)==1760,all(j$success.new[ridge]),all(j$n_train.old[ridge]==j$n_train.new[ridge]),all(j$n_test.old[ridge]==j$n_test.new[ridge]))
eligible<-ridge & is.finite(j$auc.old)
stopifnot(sum(eligible)>0)
err<-abs(j$auc.old[eligible]-j$auc.new[eligible])
cat("Audited ridge AUC cells:",sum(eligible),"max replay error:",max(err),"\n")
stopifnot(max(err)<1e-10)
# Keep previous strict replay eligibility, even if new fits recover additional rows.
a<-j[c(keys,"n_train.old","n_test.old","auc.old","ap.old","brier.old")]
names(a)[6:10]<-c("n_train","n_test","auc","ap","brier")
a$ap[eligible]<-j$ap.new[eligible];a$brier[eligible]<-j$brier.new[eligible]
a$ap[ridge&!eligible]<-NA_real_;a$brier[ridge&!eligible]<-NA_real_
models<-c("linear","quadratic","ridge_linear","ridge_quadratic","xgb_shallow","gam_low")
metrics<-c("auc","ap","brier")
w<-reshape(a[c(keys,metrics)],idvar=keys[1:4],timevar="model",direction="wide")
ac<-paste0("auc.",models);mc<-unlist(lapply(metrics,function(m)paste0(m,".",models)))
w<-w[complete.cases(w[ac]),];stopifnot(nrow(w)==876,all(complete.cases(w[mc])))
sp<-aggregate(w[mc],w[keys[1:3]],mean);stopifnot(nrow(sp)==198)
rr<-aggregate(sp[mc],sp["region"],mean)
global<-data.frame(model=models,auc=as.numeric(colMeans(rr[ac])),ap=as.numeric(colMeans(rr[paste0("ap.",models)])),brier=as.numeric(colMeans(rr[paste0("brier.",models)])))
print(global);print(rr);print(table(sp$region))
set.seed(20261129)
ci<-do.call(rbind,lapply(metrics,function(m)do.call(rbind,lapply(models[-1],function(mod){
 v<-sp[[paste0(m,".",mod)]]-sp[[paste0(m,".linear")]]
 z<-split(v,sp$region);bs<-sapply(z,function(x)replicate(4000,mean(sample(x,length(x),replace=TRUE))))
 q<-quantile(rowMeans(bs),c(.025,.975))
 data.frame(metric=m,model=mod,mean=mean(vapply(z,mean,0.0)),lower=q[1],upper=q[2])
}))))
print(ci)
for(n in c("a","w","sp","rr","global","ci"))write.csv(get(n),file.path("results/pa_final",paste0(n,".csv")),row.names=FALSE)
