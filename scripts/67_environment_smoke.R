# Synthetic environment check only; not a reproduction of ecological benchmark estimates.
dir.create("results/environment_smoke",recursive=TRUE,showWarnings=FALSE)
pins<-read.csv("docs/core_package_pins.csv",colClasses="character")
pins<-pins[pins$scope=="main",]
actual<-vapply(pins$package,function(p)as.character(packageVersion(p)),character(1))
# R normalizes package-version separators.
stopifnot(getRversion()==package_version("4.5.2"))
stopifnot(all(vapply(seq_len(nrow(pins)),function(i)package_version(actual[i])==package_version(pins$version[i]),logical(1))))
write.csv(data.frame(package=pins$package,expected=pins$version,installed=unname(actual)),"results/environment_smoke/core_versions.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"results/environment_smoke/sessionInfo.txt")
writeLines(capture.output(sf::sf_extSoftVersion()),"results/environment_smoke/spatial_libraries.txt")
write.csv(as.data.frame(installed.packages()[,c("Package","Version","Built")]),"results/environment_smoke/installed_packages.csv",row.names=FALSE)
set.seed(20261125)
n<-240
d<-data.frame(x=rnorm(n),z=rnorm(n),group=factor(rep(1:12,each=20)))
d$y<-rbinom(n,1,plogis(.6*d$x-.4*d$z+.3*d$x^2+rep(rnorm(12,sd=.3),each=20)))
tr<-1:180;te<-181:240
x<-as.matrix(d[c("x","z")]);y<-d$y
xq<-cbind(x,x^2)
source("scripts/ridge_path.R")
library(glmnet)
checks<-list()
record<-function(name,expr){
  r<-tryCatch({v<-force(expr);stopifnot(length(v)==length(te),all(is.finite(v)));list(model=name,status="PASS",message="")},error=function(e)list(model=name,status="FAIL",message=conditionMessage(e)))
  checks[[length(checks)+1]]<<-as.data.frame(r)
}
record("GLM",predict(glm(y~x+z,data=d[tr,],family=binomial()),d[te,],type="response"))
record("quadratic GLM",predict(glm(y~x+z+I(x^2)+I(z^2),data=d[tr,],family=binomial()),d[te,],type="response"))
record("ridge linear",as.numeric(predict(ridge_path(x[tr,],y[tr],.01),x[te,],s=.01,type="response")))
record("ridge quadratic",as.numeric(predict(ridge_path(xq[tr,],y[tr],.01),xq[te,],s=.01,type="response")))
record("XGBoost",predict(xgboost::xgb.train(params=list(objective="binary:logistic",max_depth=2,eta=.05,nthread=1),data=xgboost::xgb.DMatrix(x[tr,],label=y[tr]),nrounds=100,verbose=0),xgboost::xgb.DMatrix(x[te,])))
record("GAM",predict(mgcv::gam(y~s(x,bs="cr",k=4)+s(z,bs="cr",k=4),data=d[tr,],family=binomial(),method="REML",select=TRUE),d[te,],type="response"))
record("MaxEnt",{
  a<-d[tr,c("x","z")];b<-d[te,c("x","z")]
  f<-maxnet::maxnet(y[tr],a,f=maxnet::maxnet.formula(y[tr],a,classes="lqh"),regmult=1,addsamplestobackground=FALSE)
  as.numeric(predict(f,b,type="link",clamp=TRUE))
})
record("GLMM",predict(lme4::glmer(y~x+z+(1|group),data=d[tr,],family=binomial(),nAGQ=1,control=lme4::glmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000))),d[te,],type="response",allow.new.levels=TRUE))
record("nearest neighbor",as.numeric(RANN::nn2(x[tr,],x[te,],k=1)$nn.dists))
record("spatial projection",as.numeric(sf::st_coordinates(sf::st_transform(sf::st_as_sf(data.frame(lon=-105+x[te,1]/10,lat=35+x[te,2]/10),coords=c("lon","lat"),crs=4326),3857))[,1]))
out<-do.call(rbind,checks)
write.csv(out,"results/environment_smoke/checks.csv",row.names=FALSE)
print(out,row.names=FALSE)
stopifnot(all(out$status=="PASS"))
