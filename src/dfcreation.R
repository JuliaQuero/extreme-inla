# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Data frame preparation with covariates repeated over time, 
# excess occurrence and level over threshold variables
# PRE: station order is the same in all files.
#       Years: 1960-2024 (65 years). 40 stations. May-September

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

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

MJJASvector<-c()
for (i in 2:41) {
  MJJASvector<-c(MJJASvector,as.vector(MJJASTemp[,i]))
}

# Create covariables lat, long, etc repeating each value 153*65 times, 
# station by station. 
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
df <- data.frame(
  Date = rep(MJJASTemp$Date,times=40),
  year = rep(MJJASTemp$year,times=40),
  yearday = rep(MJJASTemp$yearday,times=40),
  globalday = rep(MJJASTemp$globalday,times=40),
  STAID = rep(estaciones$STAID,each=153*65),
  Tx = MJJASvector,
  LAT = rep(estaciones$LAT,each=153*65), 
  LON = rep(estaciones$LON,each=153*65),
  HGHT = log(rep(estaciones$HGHT,each=153*65)), 
  CoastDist = log(rep(estaciones$CoastDist,each=153*65)/1000+1) 
  # CoastDist in km (3 0's) 
) 

# Obtain heat wave threshold: 95 quantile for JJA months during 1971-2000
# (1 threshold for each station)
JJATemp<-Temp[grepl("^((\\d{2}[8-9]\\d)|(197[1-9])|(2000))-0[6-8]-\\d{2}$",Temp$Date), ]

# 0.95 quantile of those who are NOT NA's 
# (gives same precision as data, unlike quantile function)
thresholds<-NULL
for (i in 2:41) {
  aux<-sort(JJATemp[,i]) # sort function leaves NAs at the end
  thresholds[i-1]=aux[floor(sum(!is.na(aux))*0.95)]
}

matrix(data=c(estaciones$STANAME,thresholds),nrow=2,byrow=TRUE)
df$thresholds<-rep(thresholds,each=153*65)
# occurrence of excess (level over threshold)
df$AT<-as.integer(df$Tx>df$thresholds)
# level over threshold (intensity)
df$excess<-ifelse(df$Tx>df$thresholds, df$Tx-df$thresholds, NA)

save(df,file=paste0(path_to_repo,"data/MJJAS.RData"))
