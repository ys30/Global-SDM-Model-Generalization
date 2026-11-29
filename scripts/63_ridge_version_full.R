dir.create("results/ridge_version_full",recursive=TRUE,showWarnings=FALSE)
files<-list.files("inputs",pattern="^metrics.csv$",recursive=TRUE,full.names=TRUE)
stopifnot(length(files)==12)
a<-do.call(rbind,lapply(files,read.csv))
keys<-c("region","group","species","fold","spec","method")
stopifnot(nrow(a)==21120,!anyDuplicated(a[c(keys,"version")]),length(unique(a$version))==2)
a$abs_auc_error<-abs(a$auc-a$ref_auc)
safe<-function(x,p)if(any(is.finite(x)))unname(quantile(x[is.finite(x)],p))else NA_real_
groups<-split(a,interaction(a$region,a$version,a$spec,a$method,drop=TRUE))
s<-do.call(rbind,lapply(groups,function(d)data.frame(d[1,c("region","version","spec","method")],n=nrow(d),success=sum(d$success),failed=sum(!d$success),auc_median=safe(d$abs_auc_error,.5),auc_p95=safe(d$abs_auc_error,.95),auc_max=safe(d$abs_auc_error,1),link_median=safe(d$link_rmse,.5),link_p95=safe(d$link_rmse,.95),link_max=safe(d$link_rmse,1),grad_max=safe(d$max_grad,1),optim_fail=sum(d$optim_code!=0))))
v<-sort(unique(a$version));j<-merge(a[a$version==v[1],],a[a$version==v[2],],by=keys,suffixes=c(".old",".new"))
stopifnot(nrow(j)==10560,all(j$n_train.old==j$n_train.new),all(j$n_test.old==j$n_test.new),max(abs(j$ref_auc.old-j$ref_auc.new))<1e-10)
j$auc_diff<-abs(j$auc.old-j$auc.new);j$link_error_diff<-abs(j$link_rmse.old-j$link_rmse.new)
g<-split(j,interaction(j$region,j$spec,j$method,drop=TRUE))
z<-do.call(rbind,lapply(g,function(d)data.frame(d[1,c("region","spec","method")],n=nrow(d),discordant_success=sum(d$success.old!=d$success.new),auc_diff_max=safe(d$auc_diff,1),link_rmse_diff_max=safe(d$link_error_diff,1))))
print(s,row.names=FALSE);print(z,row.names=FALSE)
cat("Failure diagnostics:\n");print(with(a[!a$success,],table(version,region,method,jerr,useNA="ifany")));print(table(a$warnings[!a$success]))
write.csv(s,"results/ridge_version_full/summary.csv",row.names=FALSE)
write.csv(z,"results/ridge_version_full/cross_version.csv",row.names=FALSE)
write.csv(a[!a$success,],"results/ridge_version_full/failures.csv",row.names=FALSE)
write.csv(j,"results/ridge_version_full/paired.csv",row.names=FALSE)

# Pre-specified numerical error flags; retain all attempts, not just successful fits.
a$severe<-!a$success | (!is.na(a$abs_auc_error)&a$abs_auc_error>.01) | (!is.na(a$link_rmse)&a$link_rmse>.1)
a$ref_valid<-a$optim_code==0 & is.finite(a$max_grad) & a$max_grad<1e-5
stopifnot(all(a$ref_valid))
# Avoid duplicated versions in exploratory covariate diagnostics.
d<-a[a$version=="5.2",]
f<-do.call(rbind,lapply(list.files("inputs/novelty",pattern="^features.csv$",recursive=TRUE,full.names=TRUE),read.csv))
stopifnot(!anyDuplicated(f[keys[1:4]]))
d<-merge(d,f,by=keys[1:4],suffixes=c("","_feature"),all.x=TRUE)
stopifnot(nrow(d)==10560,all(d$n_train==d$n_train_feature),all(d$n_test==d$n_test_feature))
d$prevalence<-d$train_presence/d$n_train
d$minority_n<-pmin(d$train_presence,d$n_train-d$train_presence)
m<-c("n_train","minority_n","prevalence","geo_median","env_median","outside_fraction")
h<-d[d$method%in%c("single_default","single_tight"),]
t<-do.call(rbind,lapply(split(h,interaction(h$method,h$spec,h$severe,drop=TRUE)),function(x)data.frame(x[1,c("method","spec","severe")],n=nrow(x),as.list(vapply(x[m],median,0.0)))))
print(t,row.names=FALSE)
print(with(d,table(region,spec,method,severe)))
write.csv(t,"results/ridge_version_full/anomaly_features.csv",row.names=FALSE)
write.csv(d,"results/ridge_version_full/anomaly_cells.csv",row.names=FALSE)
writeLines("Exploratory numerical flags: failure OR absolute AUC error >0.01 OR link RMSE >0.1. Features are descriptive, potentially confounded by region and not causal. Versions not duplicated in feature comparisons. Predictor collinearity not yet measured.","results/ridge_version_full/README.txt")
