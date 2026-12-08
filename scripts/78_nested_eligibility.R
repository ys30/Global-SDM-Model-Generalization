library(disdat)
library(sf)
set.seed(20261125)
dir.create("results/nested_eligibility",recursive=TRUE,showWarnings=FALSE)
regions <- list(AWT=c("bird","plant"),CAN=NA_character_,NSW=c("ba","db","nb","ot","ou","rt","ru","sr"),NZ=NA_character_,SA=NA_character_,SWI=NA_character_)
cats<-list(AWT=character(),CAN="ontveg",NSW="vegsys",NZ=c("age","toxicats"),SA=character(),SWI="calc")
prep<-function(env,continuous,categorical,tr,te){
 supported<-rep(TRUE,length(te))
 for(p in categorical)supported<-supported & env[[p]][te]%in%unique(env[[p]][tr])
 te<-te[supported]
 x<-as.data.frame(env[continuous]);names(x)<-paste0("v",seq_along(continuous))
 mu<-vapply(x[tr,,drop=FALSE],mean,0.0);sdv<-vapply(x[tr,,drop=FALSE],sd,0.0)
 keep<-is.finite(sdv)&sdv>0
 x<-as.data.frame(scale(x[,keep,drop=FALSE],center=mu[keep],scale=sdv[keep]))
 num<-names(x)
 for(j in seq_along(categorical)){
 lev<-sort(unique(env[[categorical[j]]][tr]))
 if(length(lev)>1)for(h in seq_along(lev)[-1])x[[paste0("cat",j,"_",h)]]<-as.numeric(env[[categorical[j]]]==lev[h])
 }
 if(!ncol(x))return(NULL)
 list(x=as.matrix(x[tr,,drop=FALSE]),z=as.matrix(x[te,,drop=FALSE]),q=as.matrix(cbind(x,x[num]^2)[tr,,drop=FALSE]),qz=as.matrix(cbind(x,x[num]^2)[te,,drop=FALSE]),te=te)
}
audit<-list();taxlog<-list();out<-list()
target<-Sys.getenv("TARGET_REGION")
stopifnot(target %in% names(regions))
for(r in target)for(g in regions[[r]]){
 group<-if(is.na(g))NULL else g;label<-if(is.na(g))"all"else g
 pa<-disPa(r,group);env<-disEnv(r,group);stopifnot(identical(pa[,1:4],env[,1:4]))
 pred<-disPredictors(r);categorical<-intersect(cats[[r]],pred);continuous<-setdiff(pred,categorical)
 ok<-complete.cases(env[pred])&is.finite(pa$x)&is.finite(pa$y)
 for(p in continuous)ok<-ok&is.finite(env[[p]])
 pts<-st_as_sf(pa[ok,],coords=c("x","y"),crs=disCRS(r))
 ll<-st_coordinates(st_transform(pts,4326));lon<-atan2(mean(sin(ll[,1]*pi/180)),mean(cos(ll[,1]*pi/180)))*180/pi;lat<-mean(ll[,2])
 xy<-st_coordinates(st_transform(pts,sprintf("+proj=aeqd +lat_0=%f +lon_0=%f +datum=WGS84 +units=m",lat,lon)))
 u<-unique(xy);if(nrow(u)<5)next
 centers<-kmeans(u,centers=5,nstart=10)$centers
 fold<-rep(NA_integer_,nrow(pa));fold[ok]<-max.col(-sapply(1:5,function(j)rowSums(sweep(xy,2,centers[j,])^2)),ties.method="first")
 # Deterministic pilot selection independent of performance, up to 3 taxa per survey group.
 taxa<-sort(names(pa)[-(1:4)])
 taxa<-taxa[vapply(taxa,function(s){y<-pa[[s]][ok];sum(y==1,na.rm=TRUE)>=10&&sum(y==0,na.rm=TRUE)>=10},logical(1))]
 all_taxa<-sort(names(pa)[-(1:4)])
 for(ss in all_taxa){yy<-pa[[ss]][ok];taxlog[[length(taxlog)+1L]]<-data.frame(region=r,group=label,species=ss,presence=sum(yy==1,na.rm=TRUE),absence=sum(yy==0,na.rm=TRUE),eligible=ss%in%taxa)}

 for(s in taxa)for(k in 1:5){
 y<-pa[[s]];valid<-ok&!is.na(y)&y%in%0:1
 tr<-which(valid&fold!=k);te<-which(valid&fold==k)
 

 inner_n<-0L;status<-"outer_ineligible";test_after<-NA_integer_;test_presence<-NA_integer_
 if(sum(y[tr]==1)>=5&&sum(y[tr]==0)>=5&&length(unique(y[te]))>=2){
 for(j in setdiff(1:5,k)){
 it<-tr[fold[tr]!=j];iv<-tr[fold[tr]==j]
 if(sum(y[it]==1)<5||sum(y[it]==0)<5||length(unique(y[iv]))<2)next
 d<-prep(env,continuous,categorical,it,iv)
 if(is.null(d)||length(unique(y[d$te]))<2)next
 inner_n<-inner_n+1L
 }
 status<-"insufficient_inner_folds"
 if(inner_n>=2){
 d<-prep(env,continuous,categorical,tr,te)
 status<-"outer_unsupported"
 if(!is.null(d)){test_after<-length(d$te);test_presence<-sum(y[d$te]==1);if(length(unique(y[d$te]))>=2)status<-"eligible_without_model_fitting"}
 }
 }
 out[[length(out)+1L]]<-data.frame(region=r,group=label,species=s,fold=k,n_train=length(tr),train_presence=sum(y[tr]==1),n_test_before=length(te),n_test=test_after,test_presence=test_presence,inner_n=inner_n,status=status)
 }
}
a<-do.call(rbind,out);t<-do.call(rbind,taxlog)
stopifnot(!anyDuplicated(a[c("region","group","species","fold")]))
write.csv(a,"results/nested_eligibility/folds.csv",row.names=FALSE)
write.csv(t,"results/nested_eligibility/taxa.csv",row.names=FALSE)
print(table(a$status));print(table(t$eligible))
writeLines(capture.output(sessionInfo()),"results/nested_eligibility/session.txt")
