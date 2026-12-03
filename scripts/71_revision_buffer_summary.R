# Run only after all twelve revision artifacts and six historical artifacts exist.
# Counts and full-arm scores are support proxies, not row identity hashes.
dir.create("results/revision_buffer_summary",recursive=TRUE,showWarnings=FALSE)
regions<-c("AWT","CAN","NSW","NZ","SA","SWI")
distances<-c(50,100,200)
keys<-c("region","group","species","fold","model")
models<-c("linear","quadratic","xgb_shallow","ridge_linear","ridge_quadratic")
read_one<-function(d,r){
 p<-if(d==100)file.path("inputs/old",paste0("buffer-recovery-",r)) else file.path("inputs/new",paste0("revision-buffer-",d,"-",r))
 a<-read.csv(file.path(p,"matched.csv"))
 f<-read.csv(file.path(p,"glm_fold_metrics.csv"))
 stopifnot(nrow(a)>0,all(a$region==r),!anyDuplicated(a[keys]),all(abs(a$delta_size+a$delta_spatial-a$delta_total)<1e-10))
 f<-f[f$arm=="full" & f$replicate==1,c(keys,"n_test","test_presence","n_train","train_presence","auc")]
 stopifnot(!anyDuplicated(f[keys]))
 j<-merge(a,f,by=keys)
 stopifnot(nrow(j)==nrow(a),max(abs(j$auc-j$auc.full_1))<1e-10)
 j$distance<-d;j
}
a<-do.call(rbind,lapply(distances,function(d)do.call(rbind,lapply(regions,function(r)read_one(d,r)))))
cell<-keys[1:4]
a$id<-do.call(paste,c(a[cell],sep="|"))
a$taxon<-do.call(paste,c(a[cell[1:3]],sep="|"))
stopifnot(!anyDuplicated(a[c(keys,"distance")]))
for(d in distances)stopifnot(all(table(a$id[a$distance==d])==5))
# Require matched full-arm support counts and numerical AUC agreement across distances.
ids<-Reduce(intersect,lapply(distances,function(d)unique(a$id[a$distance==d])))
q<-a[a$id%in%ids,]
check<-function(z)length(unique(z$n_test))==1 && length(unique(z$test_presence))==1 && length(unique(z$n_train))==1 && length(unique(z$train_presence))==1 && diff(range(z$auc.full_1))<1e-8
ok<-vapply(split(q,interaction(q$id,q$model,drop=TRUE)),check,logical(1))
bad<-unique(vapply(split(q,interaction(q$id,q$model,drop=TRUE))[!ok],function(z)z$id[1],character(1)))
common<-setdiff(ids,bad)
stopifnot(length(common)>0)
pairs<-list(c("ridge_linear","linear"),c("ridge_quadratic","quadratic"),c("quadratic","linear"),c("xgb_shallow","linear"))
out<-list();flow<-list()
set.seed(20261203)
for(scope in c("distance_specific","common_support_proxy"))for(d in distances){
 b<-a[a$distance==d & (scope=="distance_specific"|a$id%in%common),]
 sp<-aggregate(b[c("delta_size","delta_spatial","delta_total")],b[c("region","group","species","model")],mean)
 for(r in regions){
 z<-b[b$region==r,]
 flow[[length(flow)+1]]<-data.frame(scope=scope,distance=d,region=r,n_cells=length(unique(z$id)),n_taxa=length(unique(z$taxon)))
 }
 for(p in pairs)for(m in c("delta_size","delta_spatial","delta_total")){
 x<-sp[sp$model==p[1],c(cell[1:3],m)];y<-sp[sp$model==p[2],c(cell[1:3],m)]
 j<-merge(x,y,by=cell[1:3]);stopifnot(nrow(j)==nrow(x),nrow(j)==nrow(y))
 v<-split(j[[paste0(m,".x")]]-j[[paste0(m,".y")]],j$region)
 stopifnot(length(v)==6)
 bs<-sapply(v,function(x)replicate(4000,mean(sample(x,length(x),replace=TRUE))))
 ci<-quantile(rowMeans(bs),c(.025,.975))
 out[[length(out)+1]]<-data.frame(scope=scope,distance=d,contrast=paste(p[1],"minus",p[2],m,sep="_"),n_taxa=nrow(j),n_cells=length(unique(b$id)),mean=mean(vapply(v,mean,0.0)),lower=ci[1],upper=ci[2])
 }
}
write.csv(do.call(rbind,out),"results/revision_buffer_summary/S32_buffer_sensitivity.csv",row.names=FALSE)
write.csv(do.call(rbind,flow),"results/revision_buffer_summary/S33_buffer_support.csv",row.names=FALSE)
write.csv(data.frame(id=ids,passes_proxy=ids%in%common),"results/revision_buffer_summary/common_support_audit.csv",row.names=FALSE)
cat("Common keys:",length(ids),"Common support proxies:",length(common),"Excluded:",length(bad),"\n")
