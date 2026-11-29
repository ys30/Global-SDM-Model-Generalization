# Direct comparison of the two nominal leading PA configurations.
dir.create("results/pa_direct",recursive=TRUE,showWarnings=FALSE)
d<-read.csv("inputs/sp.csv")
stopifnot(nrow(d)==198,!anyDuplicated(d[c("region","group","species")]))
set.seed(20261128)
out<-do.call(rbind,lapply(c("auc","ap","brier"),function(m){
 v<-d[[paste0(m,".xgb_shallow")]]-d[[paste0(m,".ridge_linear")]]
 stopifnot(all(is.finite(v)))
 z<-split(v,d$region);stopifnot(length(z)==6)
 rr<-vapply(z,mean,0.0)
 bs<-sapply(z,function(x)replicate(4000,mean(sample(x,length(x),replace=TRUE))))
 q<-quantile(rowMeans(bs),c(.025,.975))
 loo<-sapply(names(rr),function(r)mean(rr[names(rr)!=r]))
 data.frame(metric=m,n=length(v),mean=mean(rr),lower=q[1],upper=q[2],loo_min=min(loo),loo_max=max(loo),regions_favor_xgb=sum(if(m=="brier")rr<0 else rr>0),taxa_favor_xgb=sum(if(m=="brier")v<0 else v>0))
}))
print(out);write.csv(out,"results/pa_direct/contrasts.csv",row.names=FALSE)
