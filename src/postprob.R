# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Postmodel analysis: probability of occurrence of level over threshold

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# Libraries and data ------------------
load(paste0(path_to_repo,"predprob.RData"))
# directory to save images
ruta<-paste0(path_to_repo,"probimg/")
library(stringr) # img title formatting
named<-c("Mayo","Junio","Julio","Agosto","Septiembre","Anual")
namey<-c("Todos","60","70","80","90","2000","2010","2015","1024")

###############################################################################
# Auxiliary functions
###############################################################################
# v is a 1x845397 vector (1 simulation)
# do values stand for the month/period:
# 1 - May, June, July, August, September, 6 - Anual
# yo values stand for the decades involved:
# 1 - whole period (1960-2024)
# 2 - 1960-1969 decade 3 - 1970-1979 decade 4 - 1980-1989 decade 
# 5 - 1990-1999 decade 6 - 2000-2009 decade 7 - 2010-2019 decade
# 8 - 2015-2024 period 9 - 2010-2024 decade

# Output: computes mean probability of excess during period 
#         considering do and yo over the fine grid of Spain.
master<-function(v,yo,do){
  # data
  nSim=500
  nT=65  # nº of years
  nL=153 # nº of days each year
  nP=844
  offmonth<-matrix(data=c(0,31,61,92,123,0,31,30,31,31,30,153),nrow=2,byrow=TRUE)
  offyear<-matrix(data=c(0,65,0,10,11,20,21,30,31,40,41,50,51,60,56,65,51,65),nrow=2,byrow=FALSE)
  
  # function -> mean of every day (do) in every year (yo)
  p<-c()
  for (i in seq(1,nL*nT*nP,by=nL*nT)){
    r<-c()
    for (j in seq((i+offyear[1,yo]),i+(offyear[2,yo]-1)*nL,by=nL)){
      r<-c(r,mean(v[(j+offmonth[1,do]):(j+offmonth[2,do]-1)]))
    }
    p<-c(p,mean(r))
  }
  return(p)
}

###############################################################################
# Map creation functions
###############################################################################
library("sf")
library("sp")
library("tidyverse")
library("rnaturalearth")
library(INLA)

# matrix with 844 points
library("geometries")
covars<-readRDS(paste0(path_to_repo,"data/grid.rds"))
covars$elev[covars$elev<1]<-1
df.cov<-data.frame(
  HGHT=log(covars$elev),
  CoastDist=log(covars$dist/1000+1),
  X=gm_coordinates(covars$geometry)$c1,
  Y=gm_coordinates(covars$geometry)$c2
)

mapSpatial <- function(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
                        ref = .5,  
                        zlim = NULL, 
                        picture.name = "photo.png",
                        title = expression(p["tl"](s)), 
                        legend.name = "",
                        save = FALSE,
                        breaks = 8:12 / 10,
                        label = "",
                        anno=NULL, # de 1960 a 2024
                        dist,
                        csize=0.1,
                        scatterField) {
  
  coords_limit <- as(
    SpatialPointsDataFrame(coords = coords_limit, 
                           data = coords_limit,
                           proj4string = CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0")),
    'sf')
  
  #define grid of Spain
  spain <- ne_countries(scale = "large", country = "Spain", returnclass = "sf")
  
  spain_coords <- Polygons(
    list(Polygon(st_coordinates(spain)[st_coordinates(spain)[,"L2"] == 3,1:2])),
    ID = "spain")
  spain_coords <- SpatialPolygons(list(spain_coords))
  spain_coords <- as(spain_coords, "sf")
  st_crs(spain_coords) <- st_crs(spain)
  
  # background
  world_map <- ne_countries(scale = "large", returnclass = 'sf')
  european_union <- c("Andorra","France","Morocco","Portugal","Spain","Gibraltar","Algeria")
  background <- 
    world_map %>% 
    filter(name %in% european_union) 
  
  map <- ggplot() +
    geom_sf(data = background, fill = "antiquewhite") +
    geom_tile(data = df.cov, aes(x = X, y = Y, fill = scatterField)) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = if (!is.null(ref)) ref else median(scatterField, na.rm = TRUE),
      limits = zlim,
      name = legend.name
    ) +
    coord_sf(
      xlim = coords_limit$X,
      ylim = coords_limit$Y,
      expand = FALSE
    ) +
    labs(title = str_wrap(title, width = 40), x = "Longitud", y = "Latitud") +
    theme_minimal()
  
  map <- map + coord_sf(xlim = st_coordinates(coords_limit)[,1], ylim = st_coordinates(coords_limit)[,2])# +

  if (save) {
    ggplot2::ggsave(picture.name, map, width = 8.27 / 2, height = 11.69 / 4)
  }
  
  map
}

###############################################################################
# elev and dist plots (first, normal scale. Then, log-scaled)
###############################################################################
mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), legend.name = "",breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),csize=0.1,
           ref = 100, save = TRUE,
           picture.name = paste0("/home/julia/Documentos/Uni/c8/latex/tfg/CoastDist.png"),
           title = "Distancia a la costa", 
           zlim = c(0,352),scatterField=covars$dist)

mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), legend.name = "",breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),csize=0.1,
           ref = 700, save = TRUE,
           picture.name = paste0("/home/julia/Documentos/Uni/c8/latex/tfg/HGHT.png"),
           title = "Elevación", 
           zlim = c(0,2520),scatterField=covars$elev)

mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), legend.name = "",breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),csize=0.1,
           ref = 6, save = TRUE,
           picture.name = paste0("/home/julia/Documentos/Uni/c8/latex/tfg/elev.png"),
           title = "elev(s)", 
           zlim = c(0,8),scatterField=df.cov$HGHT)

mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), legend.name = "",breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),csize=0.1,
           ref = 0.1, save = TRUE,
           picture.name = paste0("/home/julia/Documentos/Uni/c8/latex/tfg/dist.png"),
           title = "dist(s)", 
           zlim = c(0,0.3012),scatterField=df.cov$CoastDist)
###############################################################################

makemap<-function(mi,refe=0,ma,field,imgname=NULL,titulo="Spatial field"){
  if(is.null(imgname)){
    return(mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
                       ref = refe, save = FALSE,picture.name = paste0(ruta,".png"),
                       title = "Spatial random effect", legend.name = "",
                       breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),
                       csize=0.1,zlim = c(mi, ma),scatterField=field))
  }
  else{
    return(mapSpatial(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), ref = refe, save = TRUE,picture.name = paste0(ruta,imgname,".png"),title = titulo, legend.name = "",breaks = 1 + 1:4 / 20,label = paste0(10 * 1:4 / 2, "%"),csize=0.1,zlim = c(mi, ma),scatterField=field))
  }
}

# pre-processing
mprob<-do.call(rbind,matProb)
lprob<-apply(mprob,MARGIN=2,FUN=mean)
#z<-master(lprob,1,6) # example of call
# 0.1357107 #maximum probability of every map 

################################################################################
# Specific map generation
################################################################################
# 1960 annual map
p<-master(lprob,2,6)
makemap(mi=0, refe=0.05, ma=0.15, field=p, imgname=paste0("prob",named[6],namey[2]),
        titulo="Probabilidad de exceso media en década 1960")
length(which(p>0.05))/length(p)*100 # area % of > 0.05 probability
# idem 2015
p15<-master(lprob,8,6)
makemap(mi=0, refe=0.05, ma=0.15, field=p15, imgname=paste0("prob",named[6],namey[8]),
        titulo="Probabilidad de exceso media en década 2015")
length(which(p15>0.05))/length(p15)*100 # area % of > 0.05 probability
length(intersect(which(p>0.05),which(p15>0.05)))
length(which(p15>0.05))
length(which(p>0.05))
528/559*100
