# Manuscript figures 1, 3, 4 and 5, using pinned results.
dir.create("results/paper_figures_two",recursive=TRUE,showWarnings=FALSE)
pal<-c("#356B91","#B65B46","#237E73","#D19A43")
savefig<-function(name,w,h,draw){
 for(ext in c("pdf","png")){
 file<-file.path("results/paper_figures_two",paste0(name,".",ext))
 if(ext=="pdf")pdf(file,width=w,height=h,useDingbats=FALSE)else png(file,width=w,height=h,units="in",res=350,type="cairo")
 tryCatch(draw(),finally=dev.off())
 }
}
pa<-read.csv("inputs/pa/sp.csv")
stopifnot(nrow(pa)==198)
regions<-c("AWT","CAN","NSW","NZ","SA","SWI")
counts<-table(factor(pa$region,levels=regions))
# Study coverage, not a geographic map: avoid invented site coordinates.
savefig("fig01_study_design",10,5,function(){
 par(mfrow=c(1,2),mar=c(4,4,3,1),las=1)
 p<-barplot(counts,col=pal[1],border=NA,ylim=c(0,max(counts)*1.2),ylab="Matched PA taxa",main="A  Regional coverage")
 text(p,counts,counts,pos=3)
 plot.new();plot.window(xlim=c(0,1),ylim=c(0,1));title("B  Evaluation framework")
 boxes<-data.frame(y=c(.9,.72,.54,.36,.18),label=c("Six-region benchmark","PA spatial / PO independent PA","Matched model configurations","Numerical and mechanism audits","Held-region model selection"))
 for(i in seq_len(nrow(boxes))){
 y<-boxes$y[i];rect(.04,y-.06,.96,y+.06,col="#E9F0F4",border=pal[1]);text(.5,y,boxes$label[i],cex=.85)
 if(i<nrow(boxes))arrows(.5,y-.06,.5,boxes$y[i+1]+.06,length=.07)
 }
})
n<-read.csv("inputs/nested/ci.csv")
j<-read.csv("inputs/nested/j.csv")
keys<-c("region","group","species","fold")
stopifnot(!anyDuplicated(j[c(keys,"model")]))
# Compare old/new tuning gains on the same six-model complete cells.
cols<-c("ridge_l_fixed","ridge_l_tuned","ridge_q_fixed","ridge_q_tuned","xgb_fixed","xgb_tuned")
b<-reshape(j[c(keys,"model","auc_new","auc_old")],idvar=keys,timevar="model",direction="wide")
required<-as.vector(outer(c("auc_new","auc_old"),cols,paste,sep="."))
stopifnot(all(required%in%names(b)))
b<-b[complete.cases(b[required]),]
stopifnot(nrow(b)>0)
out<-list()
for(m in c("ridge_l","ridge_q","xgb"))for(v in c("old","new")){
 b$delta<-b[[paste0("auc_",v,".",m,"_tuned")]]-b[[paste0("auc_",v,".",m,"_fixed")]]
 sp<-aggregate(delta~region+group+species,b,mean);rr<-aggregate(delta~region,sp,mean)
 out[[length(out)+1]]<-data.frame(model=m,version=v,gain=mean(rr$delta),n_taxa=nrow(sp),n_cells=nrow(b))
}
t<-do.call(rbind,out);print(t)
savefig("fig03_numerical_tuning",8,4.8,function(){
 par(mar=c(5,5,3,1),las=1)
 mat<-matrix(t$gain,nrow=2);p<-barplot(mat,beside=TRUE,col=pal[1:2],border=NA,names.arg=c("Ridge L","Ridge Q","XGBoost"),ylim=range(c(mat,0))+c(-.004,.008),ylab="Tuned minus fixed AUC",main="Matched old and revised tuning gains")
 abline(h=0,col="grey50",lty=2);legend("topright",c("Original","Stable replay"),fill=pal[1:2],bty="n",cex=.8)
})
d<-read.csv("inputs/buffer/summary.csv")
stopifnot(nrow(d)==12)
savefig("fig04_buffer_mechanisms",9,5.5,function(){
 par(mar=c(5,9,3,1),las=1)
 pairs<-c("ridge_linear_minus_linear","ridge_quadratic_minus_quadratic","quadratic_minus_linear","xgb_shallow_minus_linear")
 metrics<-c("delta_size","delta_spatial","delta_total")
 plot(0,0,type="n",xlim=range(c(d$lower,d$upper,0)),ylim=c(.5,4.5),yaxt="n",ylab="",xlab="Difference in AUC change",main="Matched buffer sensitivity contrasts")
 axis(2,at=4:1,labels=c("Ridge L - Linear","Ridge Q - Quadratic","Quadratic - Linear","XGB - Linear"),las=1,cex.axis=.8);abline(v=0,lty=2,col="grey50")
 for(i in seq_along(metrics)){
 z<-d[match(paste0(pairs,"_",metrics[i]),d$contrast),];stopifnot(all(is.finite(z$mean)))
 y<-4:1+(i-2)*.18;segments(z$lower,y,z$upper,y,lwd=2,col=pal[i]);points(z$mean,y,pch=19,col=pal[i])
 }
 legend("bottomright",c("Sample-size component","Spatial component","Total change"),col=pal[1:3],pch=19,bty="n",cex=.75)
})
g<-read.csv("inputs/maxent/global.csv");c<-read.csv("inputs/maxent/contrasts.csv")
stopifnot(nrow(g)==16,nrow(c)==27)
savefig("fig05_maxent_factorial",10,4.8,function(){
 par(mfrow=c(1,2),mar=c(4.5,4.5,3,1),las=1)
 f<-c("l","lq","lqh","lqhpt");r<-c(.5,1,2,4)
 plot(1:4,rep(0,4),type="n",ylim=range(g$auc)+c(-.002,.002),xaxt="n",xlab="Regularization multiplier",ylab="AUC",main="A  Feature configuration")
 axis(1,at=1:4,labels=r)
 for(i in seq_along(f)){z<-g[g$feature==f[i],];z<-z[match(r,z$regmult),];lines(1:4,z$auc,type="b",pch=15+i,col=pal[i],lwd=2)}
 legend("bottomright",toupper(f),col=pal,pch=16:19,lty=1,bty="n",cex=.8)
 z<-c[match(paste0("lqhpt_minus_lqh_r",r),c$contrast),];stopifnot(all(is.finite(z$mean)))
 plot(1:4,z$mean,ylim=range(c(z$lower,z$upper,0)),xaxt="n",pch=19,col=pal[1],xlab="Regularization multiplier",ylab="LQHPT minus LQH AUC",main="B  Extra feature complexity")
 axis(1,at=1:4,labels=r);abline(h=0,lty=2,col="grey50");segments(1:4,z$lower,1:4,z$upper,col=pal[1],lwd=2);points(1:4,z$mean,pch=19,col=pal[1])
})
write.csv(t,"results/paper_figures_two/table_matched_tuning.csv",row.names=FALSE)
writeLines(c("Figure 1: coverage and workflow, not a geographic map.","Figure 3: old and new fixed/tuned AUC on jointly complete cells; compare with primary revised nested analysis separately.","Figure 4: matched buffer versus class-count downsampling contrasts, not causal distance effects.","Figure 5: 194 common taxa across 16 MaxEnt configurations; conditional unadjusted intervals."),"results/paper_figures_two/captions.txt")
print(list.files("results/paper_figures_two"))
