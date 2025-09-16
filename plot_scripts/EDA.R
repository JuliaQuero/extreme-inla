# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Exploratory Data Analysis
# PRE: station order is the same in all files.
#       Years: 1960-2024 (65 years). 40 stations. May-September

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# Libraries ---------------------------
library(INLA)
library(sf)
library(dplyr) # ease data management

# Note: elev and dist plot scan be found on src/postprob.R, line 135

################################################################################
# Plot stations and Spain map
################################################################################
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
Ucoords<-matrix(c(estaciones$LON,estaciones$LAT),ncol=2)
bnd<-inla.nonconvex.hull(Ucoords)
mesh<-inla.mesh.2d(boundary=bnd,max.edge=c(1, 4))
plot(mesh)
points(Ucoords, pch=16, cex=0.7) # station points
# Spain silhouette
border<-readRDS(paste0(path_to_repo,"data/spain_coords.rds"))
borderS<-st_coordinates(border)
lines(borderS, col="red", lw=3) 

###############################################################################
# Seasonality
###############################################################################
# Spain, T_x 0.1º precision
Temp<-read.csv(paste0(path_to_repo,"data/Tx_mat.csv"))
# only 365 days, there's no February 29th
length(unique(format(as.Date(Temp$Date),"%m-%d"))) 
length(Temp[grepl("02-29",Temp$Date)])

# get temperature data 
Temp$yearday <- rep(1:365,times=65)
Temp$globalday <- seq(1:23725)
Temp$year <- rep(1:65,each=365)
MJJASTemp<-Temp[grepl("^\\d{4}-0[5-9]-\\d{2}$",Temp$Date), ]

min(MJJASTemp$yearday)
max(MJJASTemp$yearday)
# For some stations, mean temperature over the years (by day)
# Sevilla -------------------------
tmedia<-c()
for (i in 121:273) {
  tmedia<-c(tmedia,mean(MJJASTemp$X423[MJJASTemp$yearday==i],na.rm=TRUE))
}
plot(seq(121,273,by=1),tmedia,type="l",xaxt="n",ylim=c(150,407),
     ylab="Temperatura (décima de ºC)",xlab="Día de mayo a septiembre"
     #main="Temperatura media para los años 1960 a 2024 según el día del año"
     )
axis(side = 1, at = c(152, 182, 213, 244), labels = c("1/6", "1/7", "1/8", "1/9"))
# Gijón -------------------------------
tmedia<-c()
for (i in 121:273) {
  tmedia<-c(tmedia,mean(MJJASTemp$X3910[MJJASTemp$yearday==i],na.rm=TRUE))
}
lines(seq(121,273,by=1),tmedia,lty=2)
# Zaragoza ----------------------------
tmedia<-c()
for (i in 121:273) {
  tmedia<-c(tmedia,mean(MJJASTemp$X238[MJJASTemp$yearday==i],na.rm=TRUE))
}
lines(seq(121,273,by=1),tmedia,lty=5)
# Salamanca ---------------------------
tmedia<-c()
for (i in 121:273) {
  tmedia<-c(tmedia,mean(MJJASTemp$X233[MJJASTemp$yearday==i],na.rm=TRUE))
}
lines(seq(121,273,by=1),tmedia,lty=4)
# Barcelona ---------------------------
tmedia<-c()
for (i in 121:273) {
  tmedia<-c(tmedia,mean(MJJASTemp$X335[MJJASTemp$yearday==i],na.rm=TRUE))
}
lines(seq(121,273,by=1),tmedia,lty=3)
# ------------------------------------
legend("topleft",
       legend = c("Sevilla", "Zaragoza", "Salamanca", "Barcelona", "Gijón"),
       lty = c(1, 5, 4, 3, 2),
       lwd = 2)

###############################################################################
# Trend: mean anual boxplots
###############################################################################
# boxplot(X336~year, data=MJJASTemp) # boxplot by station
MJJASTemp$media<-rowMeans(MJJASTemp[,2:41],na.rm=TRUE)
boxplot(media~year, data=MJJASTemp, xaxt="n",
        xlab="Año",ylab="Temperatura (en décima de ºC)"
        #main="Media en las estaciones de las temperaturas cada día de los años"
        )
axis(side=1, at=c(1,11,21,31,41,51,61),
     labels=c(1960,1970,1980,1990,2000,2010,2020))

###############################################################################
# Level over threshold EDA
###############################################################################
load(paste0(path_to_repo,"data/MJJAS.RData"))
# 3 days or longer heat wave
# auxiliary functions
contarOlas=function(v){
  r<-rle(v)
  return(length(r$lengths[r$values==1 & r$lengths >= 3]))
}
duracionOlas=function(v){
  r<- rle(v)
  longitudes<-r$lengths[r$values == 1 & r$lengths >= 3]
  if (length(longitudes)==0) return(NA)
  else return(longitudes)
}
# for some stations:
gij<-df[df$STAID=="3910",]
sco<-df[df$STAID=="1394",]
sal<-df[df$STAID=="233",]
bcn<-df[df$STAID=="2969",]
fab<-df[df$STAID=="335",]
zgz<-df[df$STAID=="238",]
dar<-df[df$STAID=="3971",]
bad<-df[df$STAID=="229",]
sev<-df[df$STAID=="423",]
# nº of excess days: sum(AT)
sum(sal$AT,na.rm=TRUE)
sum(sal$AT[which(sal$year>=46)],na.rm=TRUE) # last 20 years
sum(sal$AT[which(sal$year<=20)],na.rm=TRUE) # first 20 years

# nº of heat waves
contarOlas(sal$AT)
contarOlas(sal$AT[which(sal$year>=46)])
contarOlas(sal$AT[which(sal$year<=20)])

# mean duration of heat waves
mean(duracionOlas(sal$AT),na.rm=TRUE)
mean(duracionOlas(sal$AT[which(sal$year>=46)]),na.rm=TRUE)
mean(duracionOlas(sal$AT[which(sal$year<=20)]),na.rm=TRUE)

# mean intensity of excess: mean(excess,na.rm=TRUE) 
mean(sal$excess,na.rm=TRUE)
mean(sal$excess[which(sal$year>=46)],na.rm=TRUE)
mean(sal$excess[which(sal$year<=20)],na.rm=TRUE)

###############################################################################
# excess EDA plots
###############################################################################
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
# change names beforehand
staname<-c("Badajoz", "Retiro", "Málaga", "Navacerrada",
           "Salamanca", "San Sebastián", "Tortosa",
           "Valencia", "Zaragoza", "Fabra", "Albacete",
           "Burgos", "Ciudad Real", "A Coruña", "Murcia",
           "Sevilla", "Soria", "Bilbao", "Santiago de Compostela",
           "Ponferrada", "León", "Logroño", "Zamora", "Reus",
           "Barcelona", "Torrejón", "Vitoria", "Almería",
           "Gijón", "Cáceres", "Santander", "Castellón",
           "Huelva", "Lleida", "Madrid", "Cuatrovientos",
           "Getafe", "Morón de la frontera", "Valladolid", "Daroca")
df$STANAME<-rep(staname,each=153*65)
par(mar=c(8,4,4,1))
boxplot(excess~STANAME, data=df, las=2, cex.axis=0.7,
        xlab="",ylab="Intensidad del exceso (en décimas de ºC)"
)
par(mar=c(5.1,4.1,4.1,2.1))

boxplot(excess~year, data=df, xaxt="n",
        xlab="Año",ylab="Intensidad del exceso (en décimas de ºC)"
)
axis(side=1, at=c(1,11,21,31,41,51,61),
     labels=c(1960,1970,1980,1990,2000,2010,2020))

nexc<-c()
for (id in unique(df$STAID)){
  for (y in 1:65){
    nexc<-c(nexc,sum(df$AT[df$yearday<152 & df$STAID==id & df$year==y],na.rm=TRUE),
            sum(df$AT[df$yearday>=152 & df$yearday < 182 & df$STAID==id & df$year==y],na.rm=TRUE),
            sum(df$AT[df$yearday>= 182 & df$yearday< 213 & df$STAID==id & df$year==y],na.rm=TRUE),
            sum(df$AT[df$yearday>= 213 & df$yearday< 244 & df$STAID==id & df$year==y],na.rm=TRUE),
            sum(df$AT[df$yearday>= 244 & df$STAID==id & df$year==y],na.rm=TRUE)
            )
  }
}
excesos<-data.frame(
  nexc=nexc,
  year=rep(rep(1:65,each=5),times=40),
  month=rep(rep(1:5,times=65),times=40),
  staid=rep(estaciones$STAID,each=5*65),
  staname=rep(staname,each=5*65)
)
excesos_anuales <- excesos %>%
     group_by(staid, staname, year) %>%
     summarise(yearnexc = sum(nexc, na.rm = TRUE),.groups='drop')
# number of excesses by location
par(mar=c(8,4,4,1))
boxplot(yearnexc~staname, data=excesos_anuales, las=2, cex.axis=0.7,
        xlab="",ylab="Número de ocurrencias anuales de exceso"
)
par(mar=c(5.1,4.1,4.1,2.1))

# number of excess tendency
boxplot(yearnexc~year, data=excesos_anuales, xaxt="n",
        xlab="Año",ylab="Número de excesos al año"
)
axis(side=1, at=c(1,11,21,31,41,51,61),
     labels=c(1960,1970,1980,1990,2000,2010,2020))

# number of excess stationality
boxplot(nexc~month, data=excesos, xaxt="n",
        xlab="Mes",ylab="Número de excesos al mes"
)
axis(side=1, at=c(1:5),labels=c("Mayo","Junio","Julio","Agosto","Sept."))

# intensity stationality
# Sevilla -----------------------------
tmedia<-c()
for (i in 121:273) {
  valor<-mean(df$excess[df$STAID==423 & df$yearday==i],na.rm=TRUE)
  tmedia<-c(tmedia,ifelse (is.nan(valor), 0, valor))
}
plot(seq(121,273,by=1),tmedia,main="Sevilla",type="l",xaxt="n",ylim=c(0,50),
     ylab="Intensidad del exceso (décima de ºC)",xlab="Día de mayo a septiembre"
)
axis(side = 1, at = c(152, 182, 213, 244), labels = c("1/6", "1/7", "1/8", "1/9"))
# Gijón -------------------------------
tmedia<-c()
for (i in 121:273) {
  valor<-mean(df$excess[df$STAID == 3910 & df$yearday==i],na.rm=TRUE)
  tmedia<-c(tmedia,ifelse (is.nan(valor), 0, valor))
}
plot(seq(121,273,by=1),tmedia,main="Gijón",type="l",xaxt="n",ylim=c(0,50),
     ylab="Intensidad del exceso (décima de ºC)",xlab="Día de mayo a septiembre"
)
axis(side = 1, at = c(152, 182, 213, 244), labels = c("1/6", "1/7", "1/8", "1/9"))
# Zaragoza ----------------------------
tmedia<-c()
for (i in 121:273) {
  valor<-mean(df$excess[df$STAID==238 & df$yearday==i],na.rm=TRUE)
  tmedia<-c(tmedia,ifelse (is.nan(valor), 0, valor))
}
plot(seq(121,273,by=1),tmedia,main="Zaragoza",type="l",xaxt="n",ylim=c(0,50),
     ylab="Intensidad del exceso (décima de ºC)",xlab="Día de mayo a septiembre"
)
axis(side = 1, at = c(152, 182, 213, 244), labels = c("1/6", "1/7", "1/8", "1/9"))
# Barcelona ---------------------------
tmedia<-c()
for (i in 121:273) {
  valor<-mean(df$excess[df$STAID==335 & df$yearday==i],na.rm=TRUE)
  tmedia<-c(tmedia,ifelse (is.nan(valor), 0, valor))
}
plot(seq(121,273,by=1),tmedia,main="Barcelona",type="l",xaxt="n",ylim=c(0,50),
     ylab="Intensidad del exceso (décima de ºC)",xlab="Día de mayo a septiembre"
)
axis(side = 1, at = c(152, 182, 213, 244), labels = c("1/6", "1/7", "1/8", "1/9"))
# ------------------------------------

# yearly measures: number and duration of heatwaves
# nº of waves ------------------------
# yearly
nolas<-c()
for (y in 1:65){
  nolas<-c(nolas,contarOlas(df$AT[which(df$year==y)]))
}
plot(1:65,nolas,xaxt="n",xlab="Año",ylab="Número de olas al año")
axis(side=1, at=c(1,11,21,31,41,51,61),
     labels=c(1960,1970,1980,1990,2000,2010,2020))
# by station
nolas<-c()
anos<-c()
estacion<-c()
for (sn in sort(unique(df$STANAME))){
  for (y in 1:65){
  nolas<-c(nolas,contarOlas(df$AT[which(df$STANAME==sn & df$year==y)]))
  anos<-c(anos,y)
  estacion<-c(estacion,sn)
}}
numolas<-data.frame(
  num=nolas,
  year=anos,
  estacion=estaciones
)
par(mar=c(8,4,4,1))
boxplot(num~estacion, data=numolas, las=2, cex.axis=0.7,#ylim=c(0,40),
        xlab="",ylab="Número de olas de calor al año"
)
par(mar=c(5.1,4.1,4.1,2.1))

# duration of waves ------------------
durolas<-c()
year<-c()
estacion<-c()
stanombre<-c()
i<-1
for (y in 1:65){
  for (sn in staname){
  duraciones<-na.omit(duracionOlas(df$AT[which(df$year==y & df$STANAME == sn)]))
  if (length(duraciones)>0){
  durolas<-c(durolas,mean(duraciones))
  year<-c(year,y)
  estacion<-c(estacion,df$STAID[df$STANAME==sn])
  stanombre<-c(stanombre,sn)
  i<-i+1
  }}
}
duraciones<-data.frame(
  durolas=durolas,
  year=year,
  STAID=estacion,
  estacion=stanombre
)
# by location
par(mar=c(8,4,4,1))
boxplot(durolas~estacion, data=duraciones, las=2, cex.axis=0.7,
        xlab="",ylab="Duración de las olas de calor"
)
par(mar=c(5.1,4.1,4.1,2.1))

# annual
boxplot(durolas~year, data=duraciones, las=2, cex.axis=0.5, xaxt="n",
        xlab="Año",ylab="Duración de las olas de calor"
)
axis(side=1, las=2, cex.axis=0.5,
     at=c(seq(1,63)),
     labels=c(seq(1960,1971),seq(1973,1976),seq(1978,2024)))
# In Barcelona Aeropuerto 2003 there was an over 40 days long heatwave
