dir.create("results/supplement_v3",recursive=TRUE,showWarnings=FALSE)
file.copy(list.files("inputs/base",full.names=TRUE),"results/supplement_v3",overwrite=TRUE)
a<-read.csv("inputs/ridge/summary.csv");b<-read.csv("inputs/spec/regional.csv");c<-read.csv("inputs/spec/global.csv");d<-read.csv("inputs/block/contrasts.csv")
stopifnot(nrow(a)==144,nrow(b)==30,nrow(c)==5,nrow(d)==5,sum(a$n)==21120,sum(a$failed)==214)
map<-c(unpenalized_quadratic="quadratic_vs_linear",penalized_quadratic="penalized_quadratic",ridge_linear_gain="ridge_vs_linear",ridge_quadratic_gain="ridge_quadratic_gain",interaction="interaction")
k<-match(unname(map[c$contrast]),d$contrast)
stopifnot(!anyNA(k),max(abs(c$region_equal-d$mean[k]))<1e-9)
write.csv(a,"results/supplement_v3/S21_ridge_full.csv",row.names=FALSE)
write.csv(b,"results/supplement_v3/S22_regional_specification.csv",row.names=FALSE)
write.csv(data.frame(c,block_lower=d$lower[k],block_upper=d$upper[k],delete_min=d$delete_min[k],delete_max=d$delete_max[k]),"results/supplement_v3/S23_specification_sensitivity.csv",row.names=FALSE)
idx<-read.csv("inputs/base/table_index.csv")
idx<-rbind(idx,data.frame(table=c("S21","S22","S23"),path=c("ridge/summary.csv","spec/regional.csv","spec/global.csv + block/contrasts.csv"),description=c("Six-region numerical audit","Regional specification contrasts","Specification interaction sensitivity"),rows=c(144,30,5),filename=c("S21_ridge_full.csv","S22_regional_specification.csv","S23_specification_sensitivity.csv")))
stopifnot(nrow(idx)==23)
write.csv(idx,"results/supplement_v3/table_index.csv",row.names=FALSE)
methods<-c("single_default","single_tight","path_10","path_30","path_100","path_200")
draw2<-function(){
 par(mfrow=c(1,2),mar=c(8,4,2,1))
 z<-aggregate(cbind(n,success)~method,a,sum);z<-z[match(methods,z$method),]
 barplot(z$success/z$n,names.arg=methods,las=2,ylim=c(0,1),ylab="Successful fraction",col="grey55")
 q<-aggregate(auc_max~method,a,max);q<-q[match(methods,q$method),]
 plot(seq_along(methods),q$auc_max,log="y",xaxt="n",xlab="",ylab="Maximum absolute AUC error",pch=19);axis(1,at=1:6,labels=methods,las=2)
}
draw3<-function(){
 par(mar=c(5,9,2,1));y<-5:1
 plot(0,0,type="n",xlim=range(c(c$lower,c$upper,d$lower,d$upper)),ylim=c(.5,5.5),yaxt="n",ylab="",xlab="Paired AUC difference")
 axis(2,at=y,labels=c("Q - L","RQ - RL","RL - L","RQ - Q","Interaction"),las=1);abline(v=0,lty=2,col="grey60")
 segments(c$lower,y+.12,c$upper,y+.12,col="#356B91",lwd=2);points(c$region_equal,y+.12,pch=19,col="#356B91")
 segments(d$lower[k],y-.12,d$upper[k],y-.12,col="#237E73",lwd=2);points(d$mean[k],y-.12,pch=19,col="#237E73")
 legend("bottomright",c("Taxon","Test block"),pch=19,col=c("#356B91","#237E73"),bty="n")
}
for(i in 2:3){fun<-if(i==2)draw2 else draw3; p<-file.path("results/supplement_v3",paste0("FigS",i));pdf(paste0(p,".pdf"),width=9,height=5);fun();dev.off();png(paste0(p,".png"),width=9,height=5,units="in",res=350,type="cairo");fun();dev.off()}
writeLines(c("S21 and Fig S2: full six-region numerical audit.","S22 and S23 and Fig S3: matched PA specification contrasts, conditional descriptive intervals; no multiplicity correction or full accounting for overlapping training sets.","Sources: 46314847597, 46295167343, 46305369143, 46452141857."),"results/supplement_v3/addendum_v2.txt")
print(idx)

z<-read.csv("inputs/anomaly/coefficients.csv");stopifnot(nrow(z)==72)
write.csv(z,"results/supplement_v3/S24_anomaly_coefficients.csv",row.names=FALSE)
idx<-rbind(idx,data.frame(table="S24",path="anomaly/coefficients.csv",description="Exploratory numerical anomaly associations",rows=nrow(z),filename="S24_anomaly_coefficients.csv"));write.csv(idx,"results/supplement_v3/table_index.csv",row.names=FALSE)
