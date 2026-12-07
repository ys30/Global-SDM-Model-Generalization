library(disdat)
library(sf)
library(glmnet)
stopifnot(packageVersion("glmnet")==package_version("5.2"))
set.seed(20261125)
dir.create("results/solver_replay",recursive=TRUE,showWarnings=FALSE)
regions <- list(AWT=c("bird","plant"),CAN=NA_character_,NSW=c("ba","db","nb","ot","ou","rt","ru","sr"),NZ=NA_character_,SA=NA_character_,SWI=NA_character_)
auc <- function(y,p) { n<-as.double(sum(y==1)); m<-as.double(sum(y==0)); if(!n||!m)return(NA_real_); (sum(rank(p)[y==1])-n*(n+1)/2)/(n*m) }
cats<-list(AWT=character(),CAN="ontveg",NSW="vegsys",NZ=c("age","toxicats"),SA=character(),SWI="calc")
ap<-function(y,p){
 if(!sum(y==1))return(NA_real_)
 i<-order(p,decreasing=TRUE); y<-y[i];p<-p[i]
 end<-c(which(diff(p)!=0),length(p)); tp<-cumsum(y==1)[end]
 sum(diff(c(0,tp))/sum(y==1)*tp/end)
}
out<-list(); coverage<-list()
target<-Sys.getenv("TARGET_REGION");stopifnot(target %in% names(regions))
for(r in target) for(g in regions[[r]]){
 group<-if(is.na(g))NULL else g; label<-if(is.na(g))"all" else g
 pa<-disPa(r,group); env<-disEnv(r,group)
 stopifnot(identical(pa[,1:4],env[,1:4]))
 pred<-intersect(disPredictors(r),names(env)); stopifnot(length(pred)>0)
 categorical<-intersect(cats[[r]],pred)
 continuous<-setdiff(pred,categorical)
 stopifnot(all(vapply(env[continuous],is.numeric,logical(1))))
 ok<-complete.cases(env[pred]) & is.finite(pa$x) & is.finite(pa$y)
 for(p in continuous)ok<-ok & is.finite(env[[p]])
 # Project each survey to local azimuthal equidistant coordinates in metres.
 pts<-st_as_sf(pa[ok,],coords=c("x","y"),crs=disCRS(r))
 ll<-st_coordinates(st_transform(pts,4326))
 lon<-atan2(mean(sin(ll[,1]*pi/180)),mean(cos(ll[,1]*pi/180)))*180/pi
 lat<-mean(ll[,2])
 xy<-st_coordinates(st_transform(pts,sprintf("+proj=aeqd +lat_0=%f +lon_0=%f +datum=WGS84 +units=m",lat,lon)))
 # Five contiguous Voronoi regions; identical locations always share a fold.
 u<-unique(xy); if(nrow(u)<5)next
 set.seed(20261125L+match(r,names(regions))*100L+match(g,regions[[r]]))
 centers<-kmeans(u,centers=5,nstart=10)$centers
 distmat<-sapply(1:5,function(j)rowSums(sweep(xy,2,centers[j,])^2))
 fold<-rep(NA_integer_,nrow(pa));fold[ok]<-max.col(-distmat,ties.method="first")
 species_all<-names(pa)[-(1:4)]
shard<-as.integer(Sys.getenv("NZ_SHARD","1"));nshard<-as.integer(Sys.getenv("NZ_NSHARDS","1"));stopifnot(shard>=1,shard<=nshard)
for(s in species_all[(seq_along(species_all)-1L)%%nshard==shard-1L]){
 y<-pa[[s]]; valid<-ok & !is.na(y) & y %in% c(0,1)
 if(sum(y[valid]==1)<10||sum(y[valid]==0)<10)next
 for(k in 1:5){
 tr<-which(valid & fold!=k); te<-which(valid & fold==k)
 if(sum(y[tr]==1)<5||sum(y[tr]==0)<5||length(unique(y[te]))<2)next
 # Fit all transformations on training records only. Unsupported test levels
 # are excluded identically for all models and explicitly counted.
 old_te<-length(te)
 supported<-rep(TRUE,length(te))
 for(p in categorical)supported<-supported & env[[p]][te] %in% unique(env[[p]][tr])
 te<-te[supported]
 coverage[[length(coverage)+1L]]<-data.frame(region=r,group=label,species=s,fold=k,test_before=old_te,test_after=length(te),unseen_category=old_te-length(te))
 if(!length(te)||length(unique(y[te]))<2)next
 x<-as.data.frame(env[continuous]); names(x)<-paste0("v",seq_along(continuous))
 mu<-vapply(x[tr,,drop=FALSE],mean,0.0); sdv<-vapply(x[tr,,drop=FALSE],sd,0.0)
 keep<-is.finite(sdv)&sdv>0
 x<-as.data.frame(scale(x[,keep,drop=FALSE],center=mu[keep],scale=sdv[keep]))
 numeric_names<-names(x)
 for(j in seq_along(categorical)){
 p<-categorical[j]; lev<-sort(unique(env[[p]][tr]))
 if(length(lev)>1)for(h in seq_along(lev)[-1])x[[paste0("cat",j,"_",h)]]<-as.numeric(env[[p]]==lev[h])
 }
 if(!ncol(x))next

 for(spec in c("linear","quadratic")){
 d<-x
 if(spec=="quadratic")for(p in numeric_names)d[[paste0(p,"_sq")]]<-x[[p]]^2
 xx<-as.matrix(d[tr,,drop=FALSE]);zz<-as.matrix(d[te,,drop=FALSE]);yy<-y[tr];lam<-.01
 # Explicit population-SD scaling makes BFGS objective match glmnet standardization.
 mu<-colMeans(xx);sdv<-sqrt(colMeans(sweep(xx,2,mu)^2));keep<-is.finite(sdv)&sdv>0
 xs<-scale(xx[,keep,drop=FALSE],center=mu[keep],scale=sdv[keep]);zs<-scale(zz[,keep,drop=FALSE],center=mu[keep],scale=sdv[keep])
 loss<-function(b){eta<-drop(b[1]+xs%*%b[-1]);mean(pmax(eta,0)+log1p(exp(-abs(eta)))-yy*eta)+lam*sum(b[-1]^2)/2}
 grad<-function(b){e<-plogis(drop(b[1]+xs%*%b[-1]))-yy;c(mean(e),drop(crossprod(xs,e))/length(yy)+lam*b[-1])}
 opt<-optim(c(qlogis(mean(yy)),rep(0,ncol(xs))),loss,grad,method="BFGS",control=list(maxit=2000,reltol=1e-12))
 ref<-drop(opt$par[1]+zs%*%opt$par[-1])
 configs<-list(single_default=list(grid=lam,std=TRUE,threshold=1e-7,maxit=100000L,x=xx,z=zz),single_tight=list(grid=lam,std=TRUE,threshold=1e-12,maxit=1000000L,x=xx,z=zz),path_100=list(grid=sort(unique(c(exp(seq(log(1),log(lam),length.out=100)),lam)),decreasing=TRUE),std=TRUE,threshold=1e-12,maxit=1000000L,x=xx,z=zz))
 run_one<-function(name,cfg){
 warn<-character();fit<-NULL;p<-rep(NA_real_,length(te));obj<-NA_real_;gradient<-NA_real_
 fit<-tryCatch(withCallingHandlers(glmnet(cfg$x,yy,family="binomial",alpha=0,lambda=cfg$grid,standardize=cfg$std,thresh=cfg$threshold,maxit=cfg$maxit),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){warn<<-c(warn,conditionMessage(e));NULL})
 present<-!is.null(fit)&&any(abs(fit$lambda-lam)<1e-12)
 good<-FALSE
 if(present&&isTRUE(fit$jerr==0)){
 p<-tryCatch(as.numeric(predict(fit,cfg$z,s=lam,type="link")),error=function(e)rep(NA_real_,length(te)))
 good<-length(p)==length(te)&&all(is.finite(p))
 if(good){
 co<-as.numeric(coef(fit,s=lam))
 b<-if(cfg$std)c(co[1]+sum(mu[keep]*co[-1][keep]),sdv[keep]*co[-1][keep])else co
 obj<-loss(b)-loss(opt$par);gradient<-max(abs(grad(b)))
 }
 }
 data.frame(region=r,group=label,species=s,fold=k,spec=spec,method=name,n_train=length(tr),n_test=length(te),train_presence=sum(yy),test_presence=sum(y[te]),prevalence=mean(yy),auc=if(good)auc(y[te],plogis(p))else NA_real_,ref_auc=auc(y[te],plogis(ref)),link_rmse=if(good)sqrt(mean((p-ref)^2))else NA_real_,objective_gap=obj,gradient_max=gradient,reference_gradient=max(abs(grad(opt$par))),reference_code=opt$convergence,jerr=if(is.null(fit))NA_integer_ else fit$jerr,npasses=if(is.null(fit))NA_integer_ else fit$npasses,target_present=present,success=good,warnings=paste(unique(warn),collapse=";"))
 }
 base<-do.call(rbind,lapply(names(configs),function(n)run_one(n,configs[[n]])))
 out[[length(out)+1L]]<-base
 severe<-any(!base$success[1:2]|abs(base$auc[1:2]-base$ref_auc[1:2])>.01|base$link_rmse[1:2]>.1,na.rm=TRUE)
 if(severe){
 alt<-list(explicit_standardization=list(grid=lam,std=FALSE,threshold=1e-12,maxit=1000000L,x=xs,z=zs),two_point=list(grid=c(1,lam),std=TRUE,threshold=1e-12,maxit=1000000L,x=xx,z=zz),extended_budget=list(grid=lam,std=TRUE,threshold=1e-12,maxit=2000000L,x=xx,z=zz))
 out[[length(out)+1L]]<-do.call(rbind,lapply(names(alt),function(n)run_one(n,alt[[n]])))
 }

 }
 }
 }
}
a<-do.call(rbind,out);stopifnot(nrow(a)>0,!anyDuplicated(a[c("region","group","species","fold","spec","method")]))
write.csv(a,"results/solver_replay/metrics.csv",row.names=FALSE)
a$abs_auc_error<-abs(a$auc-a$ref_auc)
print(aggregate(cbind(abs_auc_error,link_rmse)~region+spec+method,a,median))
print(with(a,table(spec,method,success)))
writeLines(capture.output(sessionInfo()),"results/solver_replay/session_info.txt")
