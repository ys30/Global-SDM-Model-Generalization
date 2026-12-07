library(disdat);library(sf)
regions<-list(AWT=c("bird","plant"),CAN=NA_character_,NSW=c("ba","db","nb","ot","ou","rt","ru","sr"),NZ=NA_character_,SA=NA_character_,SWI=NA_character_)
cats<-list(AWT=character(),CAN="ontveg",NSW="vegsys",NZ=c("age","toxicats"),SA=character(),SWI="calc")
tax<-list();cells<-list()
for(r in names(regions)) for(g in regions[[r]]){
 group<-if(is.na(g))NULL else g;label<-if(is.na(g))"all" else g
 pa<-disPa(r,group);env<-disEnv(r,group);stopifnot(identical(pa[,1:4],env[,1:4]))
 pred<-intersect(disPredictors(r),names(env));stopifnot(length(pred)>0)
 categorical<-intersect(cats[[r]],pred);continuous<-setdiff(pred,categorical)
 stopifnot(all(vapply(env[continuous],is.numeric,logical(1))))
 ok<-complete.cases(env[pred]) & is.finite(pa$x) & is.finite(pa$y)
 for(p in continuous)ok<-ok & is.finite(env[[p]])
 pts<-st_as_sf(pa[ok,],coords=c("x","y"),crs=disCRS(r))
 ll<-st_coordinates(st_transform(pts,4326))
 lon<-atan2(mean(sin(ll[,1]*pi/180)),mean(cos(ll[,1]*pi/180)))*180/pi;lat<-mean(ll[,2])
 xy<-st_coordinates(st_transform(pts,sprintf("+proj=aeqd +lat_0=%f +lon_0=%f +datum=WGS84 +units=m",lat,lon)))
 u<-unique(xy);fold<-rep(NA_integer_,nrow(pa))
 if(nrow(u)>=5){set.seed(20261125L+match(r,names(regions))*100L+match(g,regions[[r]]))
 centers<-kmeans(u,centers=5,nstart=10)$centers
 distmat<-sapply(1:5,function(j)rowSums(sweep(xy,2,centers[j,])^2))
 fold[ok]<-max.col(-distmat,ties.method="first")}
 for(s in names(pa)[-(1:4)]){
 y<-pa[[s]];raw<-!is.na(y)&y%in%c(0,1);valid<-ok&raw
 rp<-sum(y[raw]==1);ra<-sum(y[raw]==0);vp<-sum(y[valid]==1);va<-sum(y[valid]==0)
 reason<-if(nrow(u)<5)"insufficient_unique_coordinates" else if(rp<10||ra<10)"raw_class_count_below_10" else if(vp<10||va<10)"complete_case_class_count_below_10" else "eligible"
 stages<-character()
 if(reason=="eligible")for(k in 1:5){
 tr<-which(valid&fold!=k);te<-which(valid&fold==k);nt0<-length(te);tp0<-sum(y[te]==1)
 trp<-sum(y[tr]==1);tra<-sum(y[tr]==0);status<-"eligible";nfeat<-NA_integer_
 if(trp<5||tra<5)status<-"train_class_count_below_5" else if(length(unique(y[te]))<2)status<-"test_missing_class" else {
 supported<-rep(TRUE,length(te));for(p in categorical)supported<-supported&env[[p]][te]%in%unique(env[[p]][tr]);te<-te[supported]
 if(!length(te)||length(unique(y[te]))<2)status<-"test_missing_class_after_category_filter" else {
 x<-as.data.frame(env[continuous]);sdv<-vapply(x[tr,,drop=FALSE],sd,0.0);nfeat<-sum(is.finite(sdv)&sdv>0)
 for(p in categorical)nfeat<-nfeat+max(0,length(unique(env[[p]][tr]))-1)
 if(nfeat==0)status<-"no_predictors"
 }}
 stages<-c(stages,status);cells[[length(cells)+1L]]<-data.frame(region=r,group=label,species=s,fold=k,n_train=length(tr),train_presence=trp,train_absence=tra,test_before=nt0,test_presence_before=tp0,n_test=length(te),test_presence=sum(y[te]==1),n_features=nfeat,status=status)
 }
 n_pass<-sum(stages=="eligible")
 if(reason=="eligible"&&n_pass==0)reason<-"no_eligible_fold"
 tax[[length(tax)+1L]]<-data.frame(region=r,group=label,species=s,raw_presence=rp,raw_absence=ra,complete_presence=vp,complete_absence=va,unique_coordinates=nrow(u),eligible_folds=n_pass,status=reason)
 }}
dir.create("results/pa_attrition",recursive=TRUE,showWarnings=FALSE)
t<-do.call(rbind,tax);f<-do.call(rbind,cells);stopifnot(nrow(t)==226,!anyDuplicated(t[c("region","group","species")]))
write.csv(t,"results/pa_attrition/taxa.csv",row.names=FALSE);write.csv(f,"results/pa_attrition/folds.csv",row.names=FALSE)
print(with(t,table(region,status)));print(with(f,table(region,status)));print(sum(t$eligible_folds));writeLines(capture.output(sessionInfo()),"results/pa_attrition/session.txt")
