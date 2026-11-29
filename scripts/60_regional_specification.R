# Regional specification contrasts: contextual comparison, not exact Study I replication.
dir.create("results/regional_specification",recursive=TRUE,showWarnings=FALSE)
a<-read.csv("inputs/pa/sp.csv")
stopifnot(nrow(a)==198,!anyDuplicated(a[c("region","group","species")]))
a$unpenalized_quadratic<-a$auc.quadratic-a$auc.linear
a$penalized_quadratic<-a$auc.ridge_quadratic-a$auc.ridge_linear
a$ridge_linear_gain<-a$auc.ridge_linear-a$auc.linear
a$ridge_quadratic_gain<-a$auc.ridge_quadratic-a$auc.quadratic
a$interaction<-a$penalized_quadratic-a$unpenalized_quadratic
terms<-c("unpenalized_quadratic","penalized_quadratic","ridge_linear_gain","ridge_quadratic_gain","interaction")
set.seed(20261129)
out<-do.call(rbind,lapply(split(a,a$region),function(d)do.call(rbind,lapply(terms,function(t){
 x<-d[[t]];b<-replicate(4000,mean(sample(x,length(x),replace=TRUE)));q<-quantile(b,c(.025,.975))
 data.frame(region=d$region[1],contrast=t,n=length(x),mean=mean(x),median=median(x),lower=q[1],upper=q[2],wins=sum(x>0),ties=sum(x==0))
}))))
print(out,row.names=FALSE)
# Explicit region-equal versus taxon-weighted estimands.
global<-do.call(rbind,lapply(terms,function(t){
 z<-split(a[[t]],a$region);b<-sapply(z,function(x)replicate(4000,mean(sample(x,length(x),replace=TRUE))))
 q<-quantile(rowMeans(b),c(.025,.975))
 data.frame(contrast=t,region_equal=mean(vapply(z,mean,0.0)),taxon_weighted=mean(a[[t]]),lower=q[1],upper=q[2])
}))
print(global,row.names=FALSE)
write.csv(out,"results/regional_specification/regional.csv",row.names=FALSE)
write.csv(global,"results/regional_specification/global.csv",row.names=FALSE)
write.csv(a,"results/regional_specification/taxa.csv",row.names=FALSE)
writeLines("Conditional descriptive intervals; multiple contrasts unadjusted; shared sites and training overlap remain. NSW is a contextual comparison, not an exact replication of the eight-taxon Study I.", "results/regional_specification/README.txt")
