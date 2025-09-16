# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Postmodel analysis: number and duration of heat waves

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"
# save images directory
ruta<-paste0(path_to_repo,"img90/") # create this directory or choose any

# Libraries and data ------------------
load(paste0(path_to_repo,"predicho.RData"))
library(stringr) # img title formatting
# ways to name the files
named<-c("Mayo","Junio","Julio","Agosto","Septiembre","Anual")
namey<-c("Todos","60","70","80","90","2000","2010","2015","1024")
funciones<-c("sum","contarOlas","duracionOlas")

# Notification libraries (choose bot token and chat_id yourself)
library(httr)
bot_token<-""
chat_id<-""

enviar_telegram <- function(mensaje) {
  url <- paste0("https://api.telegram.org/bot", bot_token, "/sendMessage")
  res <- POST(url, body = list(chat_id = chat_id, text = mensaje), encode = "form")
  if (res$status_code == 200) {
    message("Mensaje enviado correctamente.")
  } else {
    warning("Error enviando mensaje: ", res$status_code)
  }
}

# Nº olas de calor (nº of heat waves)
contarOlas=function(v){
  r<-rle(v)
  return(length(r$lengths[r$values==1& r$lengths >= 3]))
}

# Duración olas de calor (duration of heat waves)
duracionOlas=function(v){
  r<- rle(v)
  longitudes<-r$lengths[r$values == 1& r$lengths >= 3]
  if (length(longitudes)==0) return(NA)
	else return(longitudes)
}

###############################################################################
# Auxiliary functions
###############################################################################
# v is a 1x845397 vector (1 simulation)
# f notes the function to use: 1 nº excess, 2 nº heat waves, 3 duration of hw
# do values stand for the month/period:
# 1 - May, June, July, August, September, 6 - Anual
# yo values stand for the decades involved:
# 1 - whole period (1960-2024)
# 2 - 1960-1969 decade 3 - 1970-1979 decade 4 - 1980-1989 decade 
# 5 - 1990-1999 decade 6 - 2000-2009 decade 7 - 2010-2019 decade
# 8 - 2015-2024 period 9 - 2010-2024 decade

# Output: computes the function for those days and year and the simulation v
master<-function(v,yo,do,f){
  # data
  nSim=500
  nT=65  # nº of years
  nL=153 # nº of days within each year
  nP=844
  offmonth<-matrix(data=c(0,31,61,92,123,0,31,31,30,31,31,30,153,92),nrow=2,byrow=TRUE)
  offyear<-matrix(data=c(0,65,0,10,11,20,21,30,31,40,41,50,51,60,56,65,51,65,11,40),nrow=2,byrow=FALSE)
  fun<-get(funciones[f])
  
  # function
  p<-c()
  for (i in seq(1,nL*nT*nP,by=nL*nT)){
    r<-c()
    for (j in seq((i+offyear[1,yo]),i+(offyear[2,yo]-1)*nL,by=nL)){
      r<-c(r,fun(v[(j+offmonth[1,do]):(j+offmonth[2,do]-1)]))
    }
    p<-c(p,mean(r,na.rm=TRUE))
  }
  return(p)
}

# year, day, function. 
# Output: 3 vectors with nP observations: q0.025, mean, q0.975
#         Each vector can be used as scatterField of the mapSpatial function
getz<-function(y,d,f){
  sim_sum<-lapply(matBin,FUN=function(v) master(v,y,d,f))
  msim_sum<-do.call(rbind,sim_sum)
  return(apply(msim_sum,MARGIN=2,FUN=function(v) c(quantile(x=v,probs=0.025,na.rm=TRUE),
                                                   media=mean(v,na.rm=TRUE),
                                                   quantile(x=v,probs=0.975,na.rm=TRUE))
               )
  )
}

# y1, y2, day, function. 
# y1 is the index for the oldest period, y2 the index for the most recent period
# Computes the difference of computations of the function in those days and years.
# Output: 3 vectors with nP observations: q0.025, mean, q0.975
getdif<-function(y1,y2,d,f){
  sim_sum1<-lapply(matBin,FUN=function(v) master(v,y1,d,f))
  msim_sum1<-do.call(rbind,sim_sum1)
  sim_sum2<-lapply(matBin,FUN=function(v) master(v,y2,d,f))
  msim_sum2<-do.call(rbind,sim_sum2)
  msim_sum=msim_sum2-msim_sum1
  return(apply(msim_sum,MARGIN=2,FUN=function(v) c(quantile(x=v,probs=0.025,na.rm=TRUE),
                                                   media=mean(v,na.rm=TRUE),
                                                   quantile(x=v,probs=0.975,na.rm=TRUE))
  )
  )
}

###############################################################################
# Map creation functions
###############################################################################
library("sf")
library("sp")
library("tidyverse")
library("rnaturalearth")
library(INLA)

# 844 points grid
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
  #ggplot2::geom_point(ggplot2::aes(x = X, y = Y), data = data.frame(coords * 1000), color = "black")
  
  if (save) {
    ggplot2::ggsave(picture.name, map, width = 8.27 / 2, height = 11.69 / 4)
  }
  
  map
}

# Auxiliary function to create maps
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

mind<-c(-7.1,-1.2,-2.3)
maxd<-c(11,1.2,2.3)
# by columns. 1 nº excess, 2 nº heat waves, 3rd duration of heat waves.
minf=matrix(rep(c(0,0,3),each=3),nrow=3,ncol=3)
reff<-matrix(rep(c(0.07,0.065,4),each=3),nrow=3)
maxf<-matrix(rep(c(16.3,4,6),each=3),nrow=3)

################################################################################
# Measures for thesis
################################################################################
zco<-getdif(2,8,6,2)
zdo<-getdif(2,8,6,3)

makemap(mi=mind[2],refe=0,ma=maxd[2],field=zco[1,],imgname=paste0("dif",named[6],funciones[2],"q",1),
        titulo="Cuantil 0.025 de la diferencia media anual en nº de olas")
makemap(mi=mind[2],refe=0,ma=maxd[2],field=zco[2,],imgname=paste0("dif",named[6],funciones[2],"q",2),
        titulo="Media de la diferencia media anual en nº de olas")
makemap(mi=mind[2],refe=0,ma=maxd[2],field=zco[3,],imgname=paste0("dif",named[6],funciones[2],"q",3),
        titulo="Cuantil 0.975 de la diferencia media anual en nº de olas")
makemap(mi=mind[3],refe=0,ma=maxd[3],field=zdo[1,],imgname=paste0("dif",named[6],funciones[3],"q",1),
        titulo="Cuantil 0.025 de la diferencia media anual en duración de olas")
makemap(mi=mind[3],refe=0,ma=maxd[3],field=zdo[2,],imgname=paste0("dif",named[6],funciones[3],"q",2),
        titulo="Media de la diferencia media anual en duración de olas")
makemap(mi=mind[3],refe=0,ma=maxd[3],field=zdo[3,],imgname=paste0("dif",named[6],funciones[3],"q",3), 
        titulo="Cuantil 0.975 de la diferencia media anual en duración de olas")

## variables, not difference
titleq=c("Cuantil 0.025 ","Media ","Cuantil 0.975 ")
titlef=c("del nº de excesos medio ","del nº de olas medio ","de la duración de olas media ")
titled=c("durante mayo ","durante junio ","durante julio ","durante agosto ","durante septiembre ","anual ")
titley=c("en el periodo estudiado.","en la década de 1960.","3","4","5","6","7","en la década de 2015.","9")
## nº of heat waves annual
f=2
d=6
for (y in c(2,8)){
  z<-getz(y,d,f)
  for (q in 1:3){
    makemap(mi=minf[q,f], refe=reff[q,f], ma=maxf[q,f], field=z[q,], 
            imgname=paste0(named[d],namey[y],funciones[f],"q",q), 
            titulo=paste0(titleq[q],titlef[f],titled[d],titley[y]))
  }
}

# annual mean duration of heat waves
f=3
d=6
for (y in c(2,8)) {
  z<-getz(y,d,f)
  for (q in 1:3){
    makemap(mi=minf[q,f], refe=reff[q,f], ma=maxf[q,f], field=z[q,], 
            imgname=paste0(named[d],namey[y],funciones[f],"q",q), 
            titulo=paste0(titleq[q],titlef[f],titled[d],titley[y]))
  }
}

enviar_telegram("Archivo postmat.R ejecutado e imágenes en img/")
