# Author: Ana C. Cebrián Guajardo, Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Simulation of occurrence of extreme events over finer grid
#       Years: 1960-2024 (65 years). May-September

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# Libraries ---------------------------
library("INLA")
library(sf)
library("geometries")

# Data -------------------------------- 
load(paste0(path_to_repo,"prediccion.RData")) # modelo predicción
border<-readRDS(paste0(path_to_repo,"data/spain_coords.rds"))
borderS<-st_coordinates(border)
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
Ucoords<-matrix(c(estaciones$LON,estaciones$LAT),ncol=2)
bnd<-inla.nonconvex.hull(Ucoords)
mesh<-inla.mesh.2d(boundary=bnd,max.edge=c(1, 4)) 

# Prediction data 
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
# Other covariates
df.cov$cosi<-cos(df.cov$yearday/365)
df.cov$seni<-sin(df.cov$yearday/365)
df.cov$coscosi<-df.cov$CoastDist*cos(df.cov$yearday/365)
df.cov$cosseni<-df.cov$CoastDist*sin(df.cov$yearday/365)
df.cov$cosy<-df.cov$CoastDist*df.cov$year
df.cov$hghty<-df.cov$HGHT*df.cov$year

coord.pred<-as.matrix(df.cov[,c("LON","LAT")])
# NOTE: pred.cov is for the matrix of the linear predictor, 
#       NOT for an SPDE stack, as the one in predict.R
pred.cov<-as.matrix(df.cov[,c("HGHT","CoastDist","cosi","seni",
                              "year","coscosi","cosseni","cosy","hghty")])

###############################################################################
# Auxiliary function
###############################################################################
# CCovGrid prediction covariables
# mmesh and ccoordsGrid needed to create projection matrix with tag="pred"
simulacion=function(CCovGrid=CovGrid, nnP=nP,nnT=nT, nnL=nL,
                    ccoordsGrid=coordsGrid,mmesh=mesh,groupidx=grp.idx,ngroup=ngr,
                    nSim=500,MSel=MSelT,mseed=NULL){
  
  #Defining projection matrix for defining the spatial random effects
  #Create Ap.s: matrix with nP*nT*nL rows and G=363 columns
  Ap.s<-inla.spde.make.A(mmesh, loc=ccoordsGrid,
                         group=groupidx,n.group=ngroup)
  
  # Take sample
  if (is.null(mseed)==F)
  {
    inla.seed = as.integer(runif(1)*.Machine$integer.max)
    set.seed(mseed)
    samples<-inla.posterior.sample(n=nSim, result=MSel, add.names=FALSE,
                                   seed = inla.seed, num.threads="1:1")
  }else
  {
    samples<-inla.posterior.sample(n=nSim, result=MSel, add.names=FALSE)
  }
  
  # Get indexes to make the coefficients matrix
  #  samples is a list with nSim elements, one for each simulation
  xnames <- rownames(samples[[1]]$latent) ### collect the names of each z_{tl}(s)
  # tags <- attr(samples, ".contents")$tag # obtain name of  covariates and effectos
  idx <- lapply(c("Intercept","Cov","spatial","yearday"), function(nam) 
    which(substr(xnames, 1, nchar(nam))==nam))
  idx[[2]]<-seq(idx[[1]]+1,length(samples[[1]]$latent),by=1) # covariables
  #idx is a list with 4 elements each of  different length: 1,9,23595=363*65, 9945=65*153
  # that give the indexes where those elements are in samples[[1]]$latent
  
  # Obtain parameter sample by coefficients 
  mat.samples1 <- sapply(samples, function(spl)
    c(Intercept=spl$latent[idx[[1]]], Cov=spl$latent[idx[[2]]], 
      spatial=spl$latent[idx[[3]]]))
  # yearday part
  mat.samplesaux <- sapply(samples, function(spl)	yearday=spl$latent[idx[[4]]])
  rm(xnames,idx)
  
  # Obtain summands
  mu.samp<-cbind(Intercept=1, Cov=CCovGrid,s=Ap.s)%*%mat.samples1     # matrix
  #dim(mu.samp) #  nnL*nnT*nnP x nSim  153*65*844  x 500
  lmu.samp<-lapply(seq_len(nSim), function(i,mm) mm[,i], mm=mu.samp)  # list 
  rm(mu.samp)
  # yearday part
  lsamp2<-lapply(seq_len(nSim), function(i,mm) mm[,i], mm=mat.samplesaux)
  
  
  # Obtain linear predictor
  for (j in c(1:nSim))
  {
    for (i in seq(1,nnP*nnL*nnT, by=(nnL*nnT)))
    {
      lmu.samp[[j]][i:(i+nnL*nnT-1)]<-plogis(lmu.samp[[j]][i:(i+nnL*nnT-1)]+lsamp2[[j]])
    }
  }
  
  rm(mat.samplesaux, mat.samples1, lsamp2)
  
  # Return bernoulli response
  return(lapply(c(1:nSim),FUN=function(i) rbinom(n=nnL*nnT*nnP,size=1,prob=lmu.samp[[i]])))
}

###############################################################################
# Simulation
###############################################################################
predicho<-simulacion(CCovGrid=pred.cov, nnP=844,nnL=153,nnT=65,
          ccoordsGrid=coord.pred,mmesh=mesh,
          groupidx=df.cov$year,ngroup=65,
          nSim=500,MSel=output.8.1, 
          mseed=5467
          )

# Save --------------------------------
save(predicho,file=paste0(path_to_repo,"predicho.RData"))