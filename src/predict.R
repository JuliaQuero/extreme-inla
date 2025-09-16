# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Prediction over finer grid of ocurrence model

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

###############################################################################
# Libraries and needed files
###############################################################################
library("INLA")
library(sf)
library("geometries")

# Needed files
load(paste0(path_to_repo,"data/MJJAS.RData"))          # datos
load(paste0(path_to_repo,"data/Grid_Esp_Pred.RData")) # rejilla más fina

sel.ind <- rep(FALSE,length.out=ncol(df))
sel.ind[c(2,3,9,10)] <- TRUE
data.cov<-list(df[,sel.ind])

###############################################################################
# Estimation part
###############################################################################
border<-readRDS(paste0(path_to_repo,"data/spain_coords.rds"))
borderS<-st_coordinates(border)
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
Ucoords<-matrix(c(estaciones$LON,estaciones$LAT),ncol=2)
bnd<-inla.nonconvex.hull(Ucoords)
mesh.est<-inla.mesh.2d(boundary=bnd,max.edge=c(1, 4)) 
coordinates.all.year <- as.matrix(df[,c("STAID","LAT","LON")])
rownames(coordinates.all.year) <- NULL
mat.est=inla.spde.make.A(mesh=mesh.est, loc=coordinates.all.year[,c("LON","LAT")],
                         group=df$year,n.group=65)
range0<-min(diff(range(estaciones$LAT)),diff(range(estaciones$LON)))/2
spde<-inla.spde2.pcmatern(mesh=mesh.est,
                          prior.range=c(range0,0.5),prior.sigma=c(1,0.1))
s.index <- inla.spde.make.index(name="spatial", n.spde=spde$n.spde,n.group=65)

stack.est<-inla.stack(data=list(AT=df$AT),
                      A=list(mat.est,1),
                      effects=list(c(s.index,list(Intercept=1)),data.cov),
                      tag="est")

range0<-min(diff(range(estaciones$LAT)),diff(range(estaciones$LON)))/2
spde<-inla.spde2.pcmatern(mesh=mesh.est,
                          prior.range=c(range0,0.5),prior.sigma=c(1,0.1))

###############################################################################
# Prediction part
###############################################################################
covars<-readRDS(paste0(path_to_repo,"data/grid.rds"))
covars$elev[covars$elev<1]<-1
df.cov<-data.frame(
  HGHT=rep(log(covars$elev),each=65*153),
  CoastDist=rep(log(covars$dist/1000+1),each=65*153),
  LON=rep(gm_coordinates(covars$geometry)$c1,each=65*153),
  LAT=rep(gm_coordinates(covars$geometry)$c2,each=65*153),
  year=rep(seq(1,65,by=1),each=153,times=844),
  yearday=rep(seq(121,273,by=1),times=65*844)
  )
coord.pred<-as.matrix(df.cov[,c("LON","LAT")])
pred.cov<-df.cov[,c("HGHT","CoastDist","yearday","year")]

mat.pred<-inla.spde.make.A(mesh=mesh.est,loc=coord.pred,
                           group=df.cov$year,n.group=65) 
stack.pred<-inla.stack(data=list(AT=NA),
                       A=list(mat.pred,1),
                       effects=list(c(s.index,list(Intercept=1)),pred.cov),
                       tag="pred")
stack.8.1<-inla.stack(stack.est,stack.pred)

###############################################################################
# Model fitting
###############################################################################
formula.8.1<- AT ~  -1 + Intercept + HGHT + 
  CoastDist*(cos(yearday/365)+sin(yearday/365)) + 
  poly(year,degree=1,raw=TRUE):(CoastDist+HGHT) + poly(year,degree=1,raw=TRUE) +
  f(spatial,model=spde,
    group=spatial.group,control.group=list(model="iid")) +
  f(yearday,model="ar1",replicate = year)

load(paste0(path_to_repo,"data/FSxyiidAd.RData"))
output.8.1<-inla(formula=formula.8.1, data=inla.stack.data(stack.8.1, spde=spde),
                family="binomial",
                control.predictor=list(A=inla.stack.A(stack.8.1),compute=TRUE), 
                control.compute=list(dic=FALSE,cpo=FALSE,waic=FALSE,openmp.strategy="huge",
                                     config=TRUE),
                control.mode=list(result=output.8.est,restart=T), 
                verbose=TRUE,
                num.threads=16)
summary(output.8.1)

# Saving ------------------------------
save(output.8.1,file=paste0(path_to_repo,"prediccion.RData"))