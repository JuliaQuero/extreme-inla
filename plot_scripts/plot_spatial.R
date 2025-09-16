# Author: Ana C. Cebrián Guajardo, Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Plots spatial random effects of models

# Set path to repository directory ---- !!!!!!!!!
path_to_repo<-"~/Documentos/Uni/c8/TFGMat/"
#path_to_repo<-"C:/Users/PC/Desktop/Julia/"

# Libraries ---------------------------
library("sf")
library("sp")
library("tidyverse")
library("rnaturalearth")
library(INLA)

###############################################################################
# Auxiliary function
###############################################################################
mapSpatialE <- function(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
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
			   mmesh=mesh,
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
  
  gridaux <- st_make_grid(spain, cellsize = csize, what = "centers")
  grid <- st_intersection(gridaux, spain_coords)
  mgrid<-t(sapply(grid, FUN=as.vector, simplify = TRUE))

  gprojSp<-inla.mesh.projector(mmesh,loc=mgrid)
  if(is.null(anno)){
  Z<-inla.mesh.project(projector=gprojSp, field=scatterField)
  } else{ # notar que mesh$n=363
    campo<-scatterField[((anno-1960)*363+1):((anno-1959)*363)]
    Z<-inla.mesh.project(projector=gprojSp, field=campo)
  }
  # background
  world_map <- ne_countries(scale = "large", returnclass = 'sf')
  european_union <- c("Andorra","France","Morocco","Portugal","Spain","Gibraltar","Algeria")
  background <- 
    world_map %>% 
    filter(name %in% european_union) 
  
  map <- ggplot(data = background) + 
    geom_sf(fill="antiquewhite") + 
    xlab("Longitud") + ylab("Latitud") + ggtitle(title) +
    theme(panel.background = element_rect(fill = "aliceblue"),
          axis.text.x=element_text(size=6),
          axis.text.y=element_text(size=6,angle=90),
          axis.title=element_text(size=10,face="bold")) + 
    geom_tile(data = grid, ggplot2::aes(x = st_coordinates(grid)[,1], y = st_coordinates(grid)[,2], fill = Z)) + 
    scale_fill_gradient2(midpoint = ref, low = scales::muted("blue"), mid = "white", high = scales::muted("red"), space = "Lab", limits = zlim, name = legend.name)
  
  
  map <- map + coord_sf(xlim = st_coordinates(coords_limit)[,1], ylim = st_coordinates(coords_limit)[,2])# +
  #ggplot2::geom_point(ggplot2::aes(x = X, y = Y), data = data.frame(coords * 1000), color = "black")
  
  if (save) {
    ggplot2::ggsave(picture.name, map, width = 8.27 / 2, height = 11.69 / 4)
  }
  
  map
}

###############################################################################
# Spatial plots for model coefficients
###############################################################################
# mesh definition
border<-readRDS(paste0(path_to_repo,"data/spain_coords.rds"))
library(sf)
borderS<-st_coordinates(border)
estaciones<-read.csv(paste0(path_to_repo,"data/geo_peninsula_zones.csv"))
Ucoords<-matrix(c(estaciones$LON,estaciones$LAT),ncol=2)
bnd<-inla.nonconvex.hull(Ucoords)
mesh<-inla.mesh.2d(boundary=bnd,max.edge=c(1, 4))

# FSAdiid plot (b_0(s))
load(paste0(path_to_repo,"FSAdiid.RData"))
mapSpatialE(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
            ref = 0,#sum(1 / 1:62),  
            #zlim = c(-0.5, 0.8), # for FSAdiid
            zlim = c(-3, 3.5), # same as est
            save = FALSE,
            title = "Efecto espacial en modelo FSAdiid", 
            legend.name = "",
            breaks = 1 + 1:4 / 20,
            label = paste0(10 * 1:4 / 2, "%"),
            csize=0.1,
            mmesh=mesh,
            scatterField=output.5$summary.random$spatial$mean)

# FSxyiidAd plots (\zeta_{1960}, etc.)
load(paste0(path_to_repo,"FSxyiidAd.RData"))
mapSpatialE(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
            ref = 0,#sum(1 / 1:62),  
            zlim = c(-3, 3.5), # para est
            save = FALSE,
            title = "Año 1960", 
            legend.name = "",
            breaks = 1 + 1:4 / 20,
            label = paste0(10 * 1:4 / 2, "%"),
            csize=0.1,
            mmesh=mesh,
            anno=1960,
            scatterField = output.8.est$summary.random$spatial$mean)
mapSpatialE(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
            ref = 0,#sum(1 / 1:62),  
            zlim = c(-3, 3.5), # para est
            save = FALSE,
            title = "Año 1992", 
            legend.name = "",
            breaks = 1 + 1:4 / 20,
            label = paste0(10 * 1:4 / 2, "%"),
            csize=0.1,
            mmesh=mesh,
            anno=1992,
            scatterField = output.8.est$summary.random$spatial$mean)
mapSpatialE(coords_limit = data.frame(X = c(-10, 4), Y = c(35.5, 44)), 
            ref = 0,#sum(1 / 1:62),  
            zlim = c(-3, 3.5), # para est
            save = FALSE,
            title = "Año 2024", 
            legend.name = "",
            breaks = 1 + 1:4 / 20,
            label = paste0(10 * 1:4 / 2, "%"),
            csize=0.1,
            mmesh=mesh,
            anno=2024,
            scatterField = output.8.est$summary.random$spatial$mean)
