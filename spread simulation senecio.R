# DISPERSAL SIMULATION FUNCTION ------------------------------------------------

setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")

# load packages: ====
library(terra)
library(dplyr)
library(sf)
library(gridprocess) # devtools::install_github("ethanplunkett/gridprocess")
library(mltools)
library(purrr)
library(mirai)

# read other functions: ====
# dispersal() function:
source("code/PredictiveAliens-Model_git/[function] parallel dispersal function.R") 

# helper function to convert SDM outputs to gridprocess-usable resistance matrices:
source("code/PredictiveAliens-Model_git/[function] make resistance matrices.R")

# helper function to remove duplicated records:
source("code/PredictiveAliens-Model_git/[function] remove duplicated occurrence records.R")

# st_erase():
source("code/PredictiveAliens-Model_git/[function] st_erase.R")

source("code/PredictiveAliens-Model_git/[function] parallel dispersal function v2.R") 
traffic.m.exp <- readRDS("data/traffic data/all.traffic.matrix.exp.RDS")

#
#
#
#
#
# SENECIO INAEQUIDENS ----------------------------------------------------------
# define inputs needed for function:
mask.thresh = 200

## data preparation ------------------------------------------------------------
### geographic reference -------------------------------------------------------
ref.raster <- rast("data/simulation input data/senecio inaequidens/sen.ina.biomod.ensemble.interpolated.tif") |>
  mean(na.rm = TRUE)

names(ref.raster) <- "layer"
empty.r <- ref.raster
empty.r[!is.na(empty.r)] <- 0 # create empty raster with no connections or anything

ger <- st_read("data/environmental data/gadm41_DEU.gpkg", # to crop to germany
               layer = "ADM_ADM_0") %>%
  st_transform(st_crs(ref.raster))

### occurrence data (CASPIAN & gbif) -------------------------------------------
sen.spread <- data.table::fread("data/species occurrence data/senecio inaequidens/SenecioSpread_HegerBoehmerCaspianSuppl.csv") # data from Hanno for the Caspian suppl map
sen.spread <- sen.spread[, -c(2, 3)]
sen.gbif <- read.csv("data/species occurrence data/senecio inaequidens/gbif.22.01.2026.csv", sep = "\t")
sen.gbif <- tibble(
  Long = sen.gbif$decimalLongitude,
  Lat = sen.gbif$decimalLatitude,
  year = sen.gbif$year
) %>%
  na.omit()
sen.spread <- bind_rows(sen.spread, sen.gbif)

sen.spread <- st_as_sf(sen.spread, coords = c("Long", "Lat"), crs = 4326) %>%
  st_transform(st_crs(ref.raster))
sen.spread <- st_intersection(sen.spread, ger$geom) 


sen.spread$decade <- sen.spread$year
# convert to decades instead of years:
sen.spread$decade[sen.spread$decade < 1979] <- 1979
sen.spread$decade[between(sen.spread$decade, 1980, 1989)] <- 1989
sen.spread$decade[between(sen.spread$decade, 1990, 1999)] <- 1999
sen.spread$decade[between(sen.spread$decade, 2000, 2009)] <- 2009
sen.spread$decade[between(sen.spread$decade, 2010, 2019)] <- 2019
sen.spread$decade[between(sen.spread$decade, 2020, 2025)] <- 2025

sen.ini <- sen.spread %>% # filter based on record day which occurrence records are used as initial distribution (i.e. starting points) in the simulation
  dplyr::filter(year <= 1979)

ini.dist.r <- empty.r %>%
  terra::mask(vect(st_buffer(sen.ini, 10000)), updatevalue = 1, inverse = TRUE) %>%
  mask(ref.raster) # has to be masked again because otherwise the buffered occurrence points extent beyond the country borders


# final reference distribution:
ref.p <- sen.spread %>%
  dplyr::filter(year <= 2009)

ref.dist.r <- c(terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(sen.spread, year <= 1989), 10000)), updatevalue = 1, inverse = TRUE),
                terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(sen.spread, year <= 1999), 10000)), updatevalue = 1, inverse = TRUE),
                terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(sen.spread, year <= 2009), 10000)), updatevalue = 1, inverse = TRUE)
)
names(ref.dist.r) <- c("ref.1989", "ref.1999", "ref.2009")
#
#
#
#
#

### read SDM map & make resistance raster for gridprocess::rawpsread() ---------
sdm <- ref.raster 

# traffic volume added:
traffic.r <- rast("data/traffic data/eu.traffic.volume.raster.german.glm.predict.complete.tiff") %>%
  project(ref.raster) %>%
  resample(ref.raster)%>%
  mask(ref.raster, inverse = FALSE)
traffic.r <- ((traffic.r - minmax(traffic.r)[1]) / (minmax(traffic.r)[2] - minmax(traffic.r)[1])) * (1000 - 1) + 1
ref.raster <- ((ref.raster - minmax(ref.raster)[1]) / (minmax(ref.raster)[2] - minmax(ref.raster)[1])) * (1000 - 1) + 1

ref.raster <- mean(ref.raster, traffic.r, na.rm = TRUE)
ref.raster <- ((ref.raster - minmax(ref.raster)[1]) / (minmax(ref.raster)[2] - minmax(ref.raster)[1])) * (1000 - 1) + 1
res.sdm <- ref.raster

res.m <- make.res.raster(input.r = ref.raster, # which raster should be converted?
                         aggregation = 1, #gbm.r is already aggregated!
                         suitability.threshold = mask.thresh, # habitat suitability threshold for establishment.
                         conversion = c(1,1.5,2,3,4,5), # conversion exponents.
                         min.res = 1, # minimum value of scale of resistance
                         max.res = 1000 # maximum value of scale of resistance. here: scale is 1 to 1000.
                         )


mask <- res.m$mask

for(i.m in 1: length(res.m$m.names)) {
  assign(res.m$m.names[i.m], res.m$m[[i.m]])
}

#
#
#
### plot to check if all data align and see what they look like. ---------------
plot(sdm)

ref.p %>% dplyr::filter(decade <= 2025) %>% 
  plot(add = TRUE, col = "yellow",
       pch = 19)
ref.p %>% dplyr::filter(decade <= 1999) %>% 
  plot(add = TRUE, col = "orange",
       pch = 19)
plot(sen.ini[, 1],
     add = TRUE,
     col = "red",
     pch = 19)
#
plot(ref.p[, 1],
     add = TRUE ,
     col = "yellow",
     pch = 19)

#
#


#
#
#
### read in urban areas --------------------------------------------------------
nodes <- st_read("data/environmental data/eur.urban.areas.gpkg", 
                 layer = "GHS.29.10.2025.points")
nodes <- nodes[lengths(st_intersects(nodes, ger)) > 0, ]# crop the nodes to the area of interest to reduce computing time and avoid errors when they lead out of the cropped rasters

# added:
nodes$suit <- NA
for(i in 1: nrow(nodes)){
  nodes$suit[i] <- mean(terra::extract(sdm, vect(st_buffer(nodes[i,], 5000)))[,2], na.rm = T)
}
nodes <- dplyr::filter(nodes, suit > mask.thresh)

nodes$occ <- terra::extract(ini.dist.r, vect(nodes))[, 2]
ini.nodes <- nodes %>% dplyr::filter(occ == 1)
ini.nodes <- ini.nodes$ID
#
#
#

### read in traffic network ----------------------------------------------------
eu.links <- st_read("data/traffic data/1031.1165ua.GHS.800km.gpkg", # this is a shapefile with all least-cost paths (i.e. open street map routes) between all pairs of urban areas
                    layer = "1031.1165ua.GHS.800km.exp.predict.w.original.data")
distances <- eu.links$length
traffic <- eu.links$predicted
eu.links$link.id <- 1:nrow(eu.links) # paths need an ID for easier use later
eu.links <- eu.links %>%
  rename(o.ID = start.ID)
eu.links <- eu.links %>%
  rename(d.ID = dest.ID)

# crop the eu.links to the area of interest to reduce computing time and avoid errors when they lead out of the cropped rasters:
eu.links <- eu.links[lengths(st_intersects(eu.links, ger)) > 0, ]
eu.links.geom <- eu.links # to save it with geometries for later plotting
eu.links <- st_drop_geometry(eu.links) # geometries not needed for use in the dispersal() function.
#
#
#

spread.val <- 1000 # used in gridprocess::rawspread within par.dispersal()
thresh.disp.factor <- 0.6 # spread.val * thresh.disp.factor. defines "how much" a cell must be reached from surrounding cells to be occupied.
time.steps <- 5 # number of iterations to be run.
agg.acc.fact <- 1 # factor by which the output is aggregated.

min.tr = quantile(eu.links$predicted, probs = 0.05, na.rm = TRUE)[[1]]
max.dist <- quantile(distances, probs = 0.95, na.rm = TRUE)

ext(ref.dist.r) == ext(ref.raster)

values(ref.raster) <- 0

## run function ----------------------------------------------------------------
out.v1 <- par.dispersal(
  land.spread = TRUE,
  net.spread = TRUE,
  spread.val = spread.val,
  thresh.disp.factor = thresh.disp.factor, 
  time.steps = time.steps,
  dist.ini = sen.ini,
  ini.nodes = ini.nodes,
  gbm.r.inv = get("power.3"),
  name.gbm.r.inv = "power.3",
  
  ref.raster = ref.raster,
  result.r = ref.raster,
  ref.dist.r = ref.dist.r,
  
  plot.result = TRUE, 
  sample.nodes.from.raster = TRUE,
  unsuitability.mask = mask,
  min.tr = min.tr,
  max.dist = max.dist,
  cores = 3
)

out[[4]] <- out[[4]] %>%
  mask(empty.r)
# 
out[[1]] <- mask(out[[1]], empty.r)

# x11()
par(mfrow = c(2,2))

plot(ini.dist.r, 
     main = "initial distribution", 
     background = "darkgrey")
plot(out[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "transformation ^5"), 
     background = "darkgrey")
plot(out[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "ini.points = green ;",
       "\nreached ua (sim.) = red"), 
     background = "darkgrey")
plot(sen.ini, add = TRUE, col = "darkgreen", pch = 19) # starting points
plot(dplyr::filter(nodes, ID %in% out[[2]])[,1], add = TRUE, col = "red", pch = 19) # reached ua
plot(ref.dist.r[[nlyr(ref.dist.r)]], 
     main = "final reference distribution", 
     background = "darkgrey")
out[[3]]

# plot(out[[4]], background = "darkgrey")


# with version 2 ====

spread.val <- 800 # used in gridprocess::rawspread within par.dispersal()
thresh.disp.factor <- 0.2 # spread.val * thresh.disp.factor. defines "how much" a cell must be reached from surrounding cells to be occupied.
time.steps <- 80 # number of iterations to be run.
agg.acc.fact <- 1 # factor by which the output is aggregated.

min.tr = quantile(eu.links$predicted, probs = 0.05, na.rm = TRUE)[[1]]
max.dist <- quantile(distances, probs = 0.95, na.rm = TRUE)

ext(ref.dist.r) == ext(ref.raster)

values(ref.raster) <- 0

out.v2 <- par.dispersal.v2(
  land.spread = TRUE,
  net.spread = TRUE,
  spread.val = spread.val,
  thresh.disp.factor = thresh.disp.factor, 
  time.steps = time.steps,
  dist.ini = sen.ini,
  ini.nodes = ini.nodes,
  gbm.r.inv = get("power.1"),
  name.gbm.r.inv = "power.1",
  
  ref.raster = ref.raster,
  result.r = ref.raster,
  ref.dist.r = ref.dist.r,
  
  propagule.pressure.threshold = 0.5,
  decay = 0.5, 
  traffic.m = traffic.m.exp,
  
  plot.result = TRUE, 
  sample.nodes.from.raster = TRUE,
  unsuitability.mask = mask,
  min.tr = min.tr,
  max.dist = max.dist,
  cores = 3
)



out.v2[[4]] <- out.v2[[4]] %>%
  mask(empty.r)
# 
out.v2[[1]] <- mask(out.v2[[1]], empty.r)

# x11()
par(mfrow = c(2,2))

plot(ini.dist.r, 
     main = "initial distribution", 
     background = "darkgrey")
plot(out.v2[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "transformation ^5"), 
     background = "darkgrey")
plot(out.v2[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "ini.points = green ;",
       "\nreached ua (sim.) = red"), 
     background = "darkgrey")
plot(sen.ini, add = TRUE, col = "darkgreen", pch = 19) # starting points
plot(dplyr::filter(nodes, ID %in% out.v2[[2]])[,1], add = TRUE, col = "red", pch = 19) # reached ua
plot(ref.dist.r[[nlyr(ref.dist.r)]], 
     main = "final reference distribution", 
     background = "darkgrey")
out.v2[[3]]

# plot(out.v2[[4]], background = "darkgrey")

par(mfrow = c(1,1))
plot(ini.dist.r,  
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)
plot(out.v2[[1]], 
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)
plot(ref.dist.r[[nlyr(ref.dist.r)]], 
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)
