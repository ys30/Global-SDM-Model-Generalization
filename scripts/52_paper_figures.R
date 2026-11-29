# Paper figures, generated directly from verified artifacts.
dir.create("results/paper_figures",recursive=TRUE,showWarnings=FALSE)
pal<-c("#356B91","#B65B46","#237E73","#78A89E","#D19A43","#827B9D")
labels<-c("Linear","Quadratic","Ridge L","Ridge Q","XGBoost","GAM")
savefig<-function(name,w,h,draw){
 for(ext in c("pdf","png")){
  file<-file.path("results/paper_figures",paste0(name,".",ext))
  if(ext=="pdf")pdf(file,width=w,height=h,useDingbats=FALSE)else png(file,width=w,height=h,units="in",res=350,type="cairo")
  tryCatch(draw(),finally=dev.off())
 }
}
a<-read.csv("inputs/pa/global.csv")
stopifnot(identical(a$model,c("linear","quadratic","ridge_linear","ridge_quadratic","xgb_shallow","gam_low")))
ci<-read.csv("inputs/pa/ci.csv")
savefig("fig02_pa_metrics",10,5,function(){
 par(mfrow=c(1,3),mar=c(7,4,3,1),las=1,cex=.9)
 for(m in c("auc","ap","brier")){
  v<-a[[m]];best<-if(m=="brier")which.min(v)else which.max(v)
  p<-barplot(v,col=ifelse(seq_along(v)==best,pal[3],"#B5C7D5"),border=NA,ylim=c(0,max(v)*1.18),ylab=switch(m,auc="ROC AUC",ap="Average precision",brier="Brier score"),main=switch(m,auc="A  Discrimination",ap="B  Precision-recall",brier="C  Probability error"),cex.main=1)
  text(p,par("usr")[3]-.02*diff(par("usr")[3:4]),labels,srt=45,adj=1,xpd=NA,cex=.8)
  text(p,v,formatC(v,digits=3,format="f"),pos=3,cex=.75)
 }
})
n<-read.csv("inputs/novelty/contrasts.csv")
p<-read.csv("inputs/novelty/prediction_global.csv")
ids<-c("M1_size","M2_prevalence","M3_class_counts","M4_geo","M5_env","M6_combined")
n<-n[match(paste0(ids,"_minus_ridge"),n$contrast),]
p<-p[match(ids,p$version),]
stopifnot(nrow(n)==6,all(is.finite(n$mean)),all(is.finite(p$rmse)))
savefig("fig08_selection",10,4.8,function(){
 par(mfrow=c(1,2),mar=c(4.5,4.6,3,1),las=1)
 y<-6:1
 plot(n$mean,y,xlim=range(c(n$lower,n$upper,0)),ylim=c(.5,6.5),yaxt="n",xlab="Selected minus fixed ridge AUC",ylab="",pch=19,col=pal[1],main="A  Paired selection gain")
 axis(2,at=y,labels=paste0("M",1:6),las=1);abline(v=0,lty=2,col="grey50");segments(n$lower,y,n$upper,y,col=pal[1],lwd=2);points(n$mean,y,pch=19,col=pal[1])
 plot(p$rmse,n$mean+a$auc[3],pch=19,col=pal[1],xlim=range(p$rmse)+c(-.0004,.0005),ylim=range(c(n$mean+a$auc[3],a$auc[3]))+c(-.002,.002),xlab="Held-region delta-AUC RMSE",ylab="Selected model AUC",main="B  Prediction vs decision")
 abline(h=a$auc[3],lty=2,col=pal[3]);text(p$rmse,n$mean+a$auc[3],paste0("M",1:6),pos=c(4,2,4,4,4,4),cex=.85)
})
h<-read.csv("inputs/hierarchical/contrasts.csv")
m<-read.csv("inputs/mechanism/intervals.csv")
stopifnot(nrow(h)==4,nrow(m)==25,!anyDuplicated(m[c("model","term")]))
savefig("fig06_hierarchical",7,4.5,function(){
 par(mar=c(4.5,11,2,1),las=1)
 y<-4:1
 plot(h$mean,y,xlim=range(c(h$lower,h$upper,0)),ylim=c(.5,4.5),yaxt="n",ylab="",xlab="Paired AUC difference",pch=19,col=pal[1])
 axis(2,at=y,labels=c("Slope - intercept","Slope - ridge","Slope - GLM","Ridge - GLM"),las=1,cex.axis=.9)
 abline(v=0,lty=2,col="grey50");segments(h$lower,y,h$upper,y,lwd=2,col=pal[1]);points(h$mean,y,pch=19,col=pal[1])
})
savefig("fig07_novelty_coefficients",8,6,function(){
 par(mar=c(5,8,2,1),las=1)
 terms<-c("log_n","logit_prev","log_geo","log_env","outside_fraction")
 mods<-c("quadratic","ridge_linear","ridge_quadratic","xgb_shallow","gam_low")
 plot(0,0,type="n",xlim=range(c(m$lower,m$upper,0)),ylim=c(.5,5.5),yaxt="n",ylab="",xlab="Standardized coefficient (relative AUC)")
 axis(2,at=5:1,labels=c("Training size","Prevalence","Geographic distance","Environmental distance","Outside range"),las=1,cex.axis=.8);abline(v=0,lty=2,col="grey50")
 for(i in seq_along(mods)){
 d<-m[m$model==mods[i],];d<-d[match(terms,d$term),];y<-5:1+(i-3)*.12
 segments(d$lower,y,d$upper,y,col=pal[i],lwd=1.5);points(d$coefficient,y,pch=19,col=pal[i],cex=.7)
 }
 legend("bottom",legend=labels[2:6],col=pal[1:5],pch=19,horiz=TRUE,bty="n",cex=.7,inset=c(0,-.18),xpd=NA)
})
write.csv(a,"results/paper_figures/table_pa_global.csv",row.names=FALSE)
write.csv(ci,"results/paper_figures/table_pa_contrasts.csv",row.names=FALSE)
writeLines(c("Figure 2: equal-region means of within-species mean fold metrics, 198 taxa / 876 common cells.","Figure 6: three-region pilot, 112 taxa; intervals conditional on species bootstrap.","Figure 7: observational within-region coefficients; conditional unadjusted bootstrap intervals.","Figure 8: held-region selection gain and relative performance prediction error; fixed ridge is a post-hoc strong benchmark.","All plots use pinned workflow artifacts. No causal or universal superiority claim."),"results/paper_figures/captions.txt")
print(list.files("results/paper_figures"))
