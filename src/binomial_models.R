# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Binomial models fitting
# PRE: station order is the same in all files.
#       Years: 1960-2024 (65 years). 40 stations. May-September

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# Libraries ---------------------------
library("INLA")
library("pROC")
load(paste0(path_to_repo,"data/MJJAS.RData"))

###############################################################################
# Base-1
###############################################################################
formula.1<-AT~ 1
output.1<-inla(formula=formula.1, data=df,
              family="binomial",
              control.predictor=list(link=1,compute=TRUE), 
              control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE))
# criteria ----------------------------
pred_probs <- output.1$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)

###############################################################################
# F
###############################################################################
formula.2<-update(formula.1,.~. +
                    HGHT + CoastDist*(cos(yearday/365)+sin(yearday/365))+
                    poly(year,degree=1,raw=TRUE):(CoastDist+HGHT) + 
                    poly(year,degree=1,raw=TRUE)
                    )
output.2<-inla(formula=formula.2, data=df,
               family="binomial",
               control.predictor=list(link=1,compute=TRUE), 
               control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE))
# criteria ----------------------------
pred_probs <- output.2$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)

###############################################################################
# FS
###############################################################################
border<-readRDS(paste0(path_to_repo,"data/spain_coords.rds"))
library(sf)
borderS<-st_coordinates(border)
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
Ucoords<-matrix(c(estaciones$LON,estaciones$LAT),ncol=2)
bnd<-inla.nonconvex.hull(Ucoords)
mesh<-inla.mesh.2d(boundary=bnd,max.edge=c(1, 4))
coordinates.all.year <- as.matrix(df[,c("STAID","LAT","LON")])
rownames(coordinates.all.year) <- NULL

proj.mat=inla.spde.make.A(mesh=mesh, loc=coordinates.all.year[,c("LON","LAT")])
range0<-min(diff(range(estaciones$LAT)),diff(range(estaciones$LON)))/2
# ?inla.spde2.pcmatern
spde<-inla.spde2.pcmatern(mesh=mesh,
                          prior.range=c(range0,0.5),prior.sigma=c(1,0.1))
s.index <- inla.spde.make.index(name="spatial", n.spde=spde$n.spde)
sel.ind <- rep(FALSE,length.out=ncol(df))
sel.ind[c(2,3,9,10)] <- TRUE
data.cov<-list(df[,sel.ind])
stack.6.8<-inla.stack(data=list(AT=df$AT),
                      A=list(proj.mat,1),
                      effects=list(c(s.index,list(Intercept=1)),data.cov),
                      tag="est")

formula.3<-update(formula.2,.~. -1+Intercept + f(spatial,model=spde))

output.3<-inla(formula=formula.3, data=inla.stack.data(stack.6.8, spde=spde),
                 family="binomial",
                 control.predictor=list(A=inla.stack.A(stack.6.8),compute=TRUE), 
               control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE))


# criteria ----------------------------
pred_probs <- output.3$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)

###############################################################################
# FSAd
###############################################################################
formula.4<-update(formula.3,.~. + f(yearday,replicate=year,model="ar1"))
output.4<-inla(formula=formula.4, data=inla.stack.data(stack.6.8, spde=spde),
               family="binomial",
               control.predictor=list(A=inla.stack.A(stack.6.8),compute=TRUE), 
               control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE))
# criteria ----------------------------
pred_probs <- output.4$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)

###############################################################################
# FSAdiid
###############################################################################
formula.5<-update(formula.4,.~. + f(year,model="iid"))
output.5<-inla(formula=formula.5, data=inla.stack.data(stack.6.8, spde=spde),
               family="binomial",
               control.predictor=list(A=inla.stack.A(stack.6.8),compute=TRUE), 
               control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE))
save(output.5,file=paste0(path_to_repo,"FSAdiid.RData"))
# criteria ----------------------------
pred_probs <- output.5$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)


###############################################################################
# FSxiidAd
###############################################################################
mat.est=inla.spde.make.A(mesh=mesh, loc=coordinates.all.year[,c("LON","LAT")],
                         group=df$year,n.group=65)
s.index <- inla.spde.make.index(name="spatialanual", n.spde=spde$n.spde,n.group=65)

stack.est<-inla.stack(data=list(AT=df$AT),
                      A=list(mat.est,1),
                      effects=list(c(s.index,list(Intercept=1)),data.cov),
                      tag="est")


formula.8<-update(formula.2,.~. -1 + Intercept + f(yearday,replicate=year,model="ar1") +
                    f(spatialanual,model=spde, group=spatialanual.group,control.group=list(model="iid"))
)
output.8.est<-inla(formula=formula.8, data=inla.stack.data(stack.est, spde=spde),
                   family="binomial",
                   control.predictor=list(A=inla.stack.A(stack.est),compute=TRUE), 
                   control.compute=list(dic=TRUE,cpo=FALSE,waic=FALSE,openmp.strategy="huge",
                                        config=TRUE), 
                   verbose=TRUE,
                   num.threads=16)

save(output.8.est,file=paste0(path_to_repo,"FSxiidAd.RData"))
# criteria ----------------------------
pred_probs <- output.8.est$summary.fitted.values$mean[1:nrow(df)]
ECM<-mean((pred_probs-df$AT)^2,na.rm=TRUE)
RMSE<-sqrt(ECM)
roc_obj<-roc(df$AT,pred_probs)
auc(roc_obj)
plot(roc_obj,print.thres=TRUE)
