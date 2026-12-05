# v3.1 T5: synthetic ridge-logistic solver audit; 10 independent cells.
suppressPackageStartupMessages(library(glmnet))
stopifnot(packageVersion("glmnet")==package_version("5.2"))
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(20261202)
beta0<-rnorm(10);seeds<-sample.int(.Machine$integer.max,10)
grid<-expand.grid(prev=c(.01,.02,.05,.1,.3),high_signal=c(FALSE,TRUE))
cell<-as.integer(Sys.getenv("SIM_CELL"));stopifnot(length(cell)==1,!is.na(cell),cell%in%1:10)
set.seed(seeds[cell]);dir.create("results/quasi_separation",recursive=TRUE,showWarnings=FALSE)
p<-10L;n<-2000L;replicates<-200L;lamvals<-c(.001,.01,.1)
prev<-grid$prev[cell];sep<-grid$high_signal[cell];beta<-beta0;if(sep)beta[1]<-4
L<-chol(.5^abs(outer(seq_len(p),seq_len(p),"-")))
auc<-function(y,z){a<-sum(y==1);b<-sum(y==0);if(a==0||b==0||any(!is.finite(z)))return(NA_real_);(sum(rank(z)[y==1])-a*(a+1)/2)/(a*b)}
rows<-list()
for(rep_id in seq_len(replicates)){
 x<-matrix(rnorm(n*p),n,p)%*%L;z<-matrix(rnorm(n*p),n,p)%*%L
 eta<-drop(x%*%beta);eta2<-drop(z%*%beta)
 b0<-uniroot(function(a)mean(plogis(a+eta))-prev,c(-100,100),tol=1e-12)$root
 y<-rbinom(n,1,plogis(b0+eta));yt<-rbinom(n,1,plogis(b0+eta2))
 mu<-colMeans(x);sdv<-sqrt(colMeans(sweep(x,2,mu)^2));xs<-scale(x,center=mu,scale=sdv);zs<-scale(z,center=mu,scale=sdv)
 for(lam in lamvals){
  ref_ok<-FALSE;ref_auc<-NA_real_;ref<-rep(NA_real_,n);gradmax<-NA_real_;opt_code<-NA_integer_
  if(length(unique(y))==2){
   loss<-function(b){u<-drop(b[1]+xs%*%b[-1]);mean(pmax(u,0)+log1p(exp(-abs(u)))-y*u)+lam*sum(b[-1]^2)/2}
   grad<-function(b){e<-plogis(drop(b[1]+xs%*%b[-1]))-y;c(mean(e),drop(crossprod(xs,e))/n+lam*b[-1])}
   opt<-tryCatch(optim(c(qlogis(mean(y)),rep(0,p)),loss,grad,method="BFGS",control=list(maxit=2000,reltol=1e-12)),error=function(e)NULL)
   if(!is.null(opt)){gradmax<-max(abs(grad(opt$par)));opt_code<-opt$convergence;ref_ok<-isTRUE(opt_code==0L&&is.finite(gradmax)&&gradmax<1e-5);if(ref_ok){ref<-drop(opt$par[1]+zs%*%opt$par[-1]);ref_auc<-auc(yt,plogis(ref))}}
  }
  for(method in c("single_default","single_tight","path_100")){
   fit<-NULL;warn<-character();err<-"";pred<-rep(NA_real_,n)
   penalties<-if(method=="path_100")sort(unique(c(exp(seq(log(1),log(1e-5),length.out=100)),lam)),decreasing=TRUE)else lam
   fit<-tryCatch(withCallingHandlers(if(method=="single_default")glmnet(x,y,family="binomial",alpha=0,lambda=penalties,standardize=TRUE)else glmnet(x,y,family="binomial",alpha=0,lambda=penalties,standardize=TRUE,thresh=1e-12,maxit=1000000),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){err<<-conditionMessage(e);NULL})
   target_present<-!is.null(fit)&&any(abs(fit$lambda-lam)<1e-12);jerr<-if(is.null(fit))NA_integer_ else fit$jerr
   if(!is.null(fit)&&isTRUE(jerr==0)&&target_present)pred<-tryCatch(as.numeric(predict(fit,z,s=lam,type="link")),error=function(e){err<<-conditionMessage(e);rep(NA_real_,n)})
   fail<-is.null(fit)||!isTRUE(jerr==0)||!target_present||length(pred)!=n||any(!is.finite(pred));au<-if(!fail)auc(yt,plogis(pred))else NA_real_
   ae<-if(!fail&&ref_ok&&is.finite(au)&&is.finite(ref_auc))abs(au-ref_auc)else NA_real_
   rows[[length(rows)+1L]]<-data.frame(cell=cell,replicate=rep_id,prevalence=prev,high_signal=sep,lambda=lam,solver=method,train_presence=sum(y),test_presence=sum(yt),failed=fail,jerr=jerr,target_present=target_present,ref_valid=ref_ok,ref_optim_code=opt_code,ref_max_grad=gradmax,ref_auc=ref_auc,auc=au,abs_auc_error=ae,link_rmse=if(!fail&&ref_ok)sqrt(mean((pred-ref)^2))else NA_real_,severe_auc_error=if(is.finite(ae))ae>.01 else NA,warnings=paste(unique(warn),collapse=";"),error=err)
  }
 }
 if(rep_id%%10L==0L){cat("cell",cell,"replicate",rep_id,"of",replicates,"\n");flush.console();write.csv(do.call(rbind,rows),sprintf("results/quasi_separation/cell_%02d.csv",cell),row.names=FALSE)}
}
res<-do.call(rbind,rows);stopifnot(nrow(res)==1800,!anyDuplicated(res[c("replicate","lambda","solver")]))
write.csv(res,sprintf("results/quasi_separation/cell_%02d.csv",cell),row.names=FALSE)
write.csv(data.frame(predictor=1:p,beta_base=beta0,beta_used=beta),sprintf("results/quasi_separation/coefficients_%02d.csv",cell),row.names=FALSE)
writeLines(capture.output(sessionInfo()),sprintf("results/quasi_separation/session_%02d.txt",cell))
