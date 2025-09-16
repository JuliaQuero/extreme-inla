# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Plots about extreme value distributions

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# libraries ---------------------------
library(evd)

par(mfrow=c(1,1))
###############################################################################
# GPD plots for various shape parameter values (appendix A)
###############################################################################
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=0),type="l",
     xlab="",ylab="",ylim=c(0,1),main=expression("Densidad para "*xi*"=0"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=0.5),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,1),main=expression("Densidad para "*xi*"=0.5"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=1),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,1),main=expression("Densidad para "*xi*"=1"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=2),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,1),main=expression("Densidad para "*xi*"=2"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=3),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,1),main=expression("Densidad para "*xi*"=3"))

plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=-0.3),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,2),main=expression("Densidad para "*xi*"=-0.3"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=-0.5),type="l",
     xlab="",ylab="",yaxt="n",ylim=c(0,2),main=expression("Densidad para "*xi*"=-0.5"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=-1),type="l",
     xlab="",ylab="",ylim=c(0,2),main=expression("Densidad para "*xi*"=-1"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=-2),type="l",
     xlab="",ylab="",ylim=c(0,10),main=expression("Densidad para "*xi*"=-2"))
plot(x=seq(-1,3,by=0.01),y=dgpd(x=seq(-1,3,by=0.01),loc=0,scale=1,shape=-3),type="l",
     xlab="",ylab="",ylim=c(0,25),main=expression("Densidad para "*xi*"=-3"))

###############################################################################
# Excess over threshold explanation plot (chapter 3)
###############################################################################
load(paste0(path_to_repo,"data/MJJAS.RData")) 

# Zaragoza: 37º threshold, STAID 238, month of july, year 2024
zar<-df$Tx[which(df$STAID==238 & df$year==65 & df$yearday<213 & df$yearday >=182)]

plot(seq(1,31),zar,type="h",xlab="Día del mes de julio de 2024",
     ylab="Tª en Zaragoza (décimas de ºC)")
abline(h=370,col="red") # threshold, 37ºC
text(x = 0, y = 380, labels = "Umbral (37ºC)", pos = 4, col = "red")

eps<-0.3 # offset for y_j, excess over threshold value
off<-10  # offset for name labels
# excess over threshold plot
j<-1
for (i in 1:length(zar)) {
  if (zar[i] > 370) {
    lines(c(i+eps, i+eps), c(370, zar[i]), lty = 2, col = "black")  # línea discontinua
    if(j<10) {text(i+eps, zar[i] + off, 
                   labels = as.expression(bquote(italic(y)[.(j)])), cex = 1.2)}
    j<-j+1
  }
}
# temperature labels
text(1, zar[1] + off, labels = as.expression(bquote(italic(x)[.(1)])), cex = 1.2)
text(2, zar[2] + off, labels = as.expression(bquote(italic(x)[.(2)])), cex = 1.2)
text(6, zar[6] + off, labels = as.expression(bquote(italic(x)[.(6)])), cex = 1.2)
