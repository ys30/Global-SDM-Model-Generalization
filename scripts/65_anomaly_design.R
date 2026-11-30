dir.create("results/anomaly_design",recursive=TRUE,showWarnings=FALSE)
a<-read.csv("inputs/full/anomaly_cells.csv")
b<-do.call(rbind,lapply(list.files("inputs/design",pattern="^features.csv$",recursive=TRUE,full.names=TRUE),read.csv))
k<-c("region","group","species","fold","spec")
stopifnot(nrow(b)==1760,!anyDuplicated(b[k]))
d<-merge(a,b,by=k,suffixes=c("","_design"),all.x=TRUE)
stopifnot(nrow(d)==10560,all(d$n_train==d$n_train_design),all(d$n_test==d$n_test_design))
h<-d[d$method%in%c("single_default","single_tight"),]
h$log_n<-log(h$n_train);h$logit_prev<-qlogis(h$prevalence);h$log_ridge_condition<-log(h$ridge_condition)
z<-do.call(rbind,lapply(split(h,interaction(h$method,h$spec,h$severe,drop=TRUE)),function(x)data.frame(x[1,c("method","spec","severe")],n=nrow(x),rank_deficient=mean(x$rank_deficient),median_max_corr=median(x$max_abs_corr),median_ridge_condition=median(x$ridge_condition))))
print(z);write.csv(z,"results/anomaly_design/descriptive.csv",row.names=FALSE)
# Within-region exploratory associations; ridge logistic regression to avoid separation.
# Standardize continuous terms across diagnostic records, region indicators unscaled.
library(glmnet)
res<-list()
for(m in unique(h$method)){
 x<-h[h$method==m,]
 X<-model.matrix(~region+spec+scale(log_n)+scale(logit_prev)+scale(log_ridge_condition)+rank_deficient+scale(env_median),x)[,-1,drop=FALSE]
 for(lam in c(.001,.01,.1)){
 fit<-glmnet(X,as.integer(x$severe),family="binomial",alpha=0,lambda=exp(seq(log(1),log(lam),length.out=100)),standardize=FALSE,thresh=1e-12,maxit=1000000)
 stopifnot(fit$jerr==0,min(abs(fit$lambda-lam))<1e-12)
 co<-as.matrix(coef(fit,s=lam));res[[length(res)+1]]<-data.frame(method=m,lambda=lam,term=rownames(co),coefficient=co[,1])
 }
}
r<-do.call(rbind,res);print(r);write.csv(r,"results/anomaly_design/coefficients.csv",row.names=FALSE)
writeLines("Exploratory penalized descriptive associations, no independent inference or causal interpretation. Design conditioning is not logistic Hessian conditioning. Shared observations and species remain.", "results/anomaly_design/README.txt")
