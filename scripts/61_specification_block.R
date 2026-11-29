# Block-deletion and block-resampling sensitivity, conditional on fitted models.
dir.create("results/specification_block",recursive=TRUE,showWarnings=FALSE)
a<-read.csv("inputs/pa/w.csv")
keys<-c("region","group","species","fold")
stopifnot(nrow(a)==876,!anyDuplicated(a[keys]))
a$ridge_vs_linear<-a$auc.ridge_linear-a$auc.linear
a$quadratic_vs_linear<-a$auc.quadratic-a$auc.linear
a$xgb_vs_ridge_auc<-a$auc.xgb_shallow-a$auc.ridge_linear
a$xgb_vs_ridge_ap<-a$ap.xgb_shallow-a$ap.ridge_linear
a$xgb_vs_ridge_brier<-a$brier.xgb_shallow-a$brier.ridge_linear
a$penalized_quadratic<-a$auc.ridge_quadratic-a$auc.ridge_linear
a$ridge_quadratic_gain<-a$auc.ridge_quadratic-a$auc.quadratic
a$interaction<-a$penalized_quadratic-a$quadratic_vs_linear
metrics<-c("quadratic_vs_linear","penalized_quadratic","ridge_vs_linear","ridge_quadratic_gain","interaction")
stopifnot(all(is.finite(as.matrix(a[metrics]))))
# Keep taxa in a shared test block together. Resample observed blocks within survey group.
# Recompute taxon means on retained folds, then region means. Taxon coverage may change.
a$block<-interaction(a$region,a$group,a$fold,drop=TRUE)
a$taxon<-interaction(a$region,a$group,a$species,drop=TRUE)
a$stratum<-interaction(a$region,a$group,drop=TRUE)
blocks<-split(as.character(a$block),a$stratum);blocks<-lapply(blocks,unique)
regions<-unique(a$region)
Y<-as.matrix(a[metrics])
estimate<-function(mult){
 den<-rowsum(mult,a$taxon,reorder=TRUE)
 num<-rowsum(Y*mult,a$taxon,reorder=TRUE)
 keep<-den[,1]>0
 z<-num[keep,,drop=FALSE]/den[keep,1]
 reg<-as.character(a$region[match(rownames(z),as.character(a$taxon))])
 stopifnot(setequal(reg,regions))
 rr<-rowsum(z,reg,reorder=TRUE)/as.numeric(table(reg)[rownames(rowsum(z,reg,reorder=TRUE))])
 c(colMeans(rr),n_taxa=sum(keep))
}
base<-estimate(rep(1,nrow(a)))
set.seed(20261129)
bs<-replicate(4000,{
 cnt<-table(unlist(lapply(blocks,function(z)sample(z,length(z),replace=TRUE))))
 mult<-as.numeric(cnt[as.character(a$block)]);mult[is.na(mult)]<-0
 estimate(mult)
})
# Delete one observed survey-group spatial block at a time.
loo<-sapply(unique(as.character(a$block)),function(b)estimate(as.numeric(a$block!=b)))
out<-data.frame(contrast=metrics,mean=base[metrics],lower=apply(bs[metrics,,drop=FALSE],1,quantile,.025),upper=apply(bs[metrics,,drop=FALSE],1,quantile,.975),delete_min=apply(loo[metrics,,drop=FALSE],1,min),delete_max=apply(loo[metrics,,drop=FALSE],1,max))
print(out);cat("Observed blocks:",length(unique(a$block)),"strata:",length(blocks),"bootstrap taxa range:",range(bs["n_taxa",]),"delete taxa range:",range(loo["n_taxa",]),"\n")
write.csv(out,"results/specification_block/contrasts.csv",row.names=FALSE)
write.csv(t(loo),"results/specification_block/delete_block.csv")
write.csv(t(bs),"results/specification_block/bootstrap.csv",row.names=FALSE)
writeLines("Conditional sensitivity only: shared test blocks resampled within survey groups; overlapping training folds and cross-group shared sites are not fully accounted for. Taxon coverage can vary; not a confirmatory CI.", "results/specification_block/README.txt")
