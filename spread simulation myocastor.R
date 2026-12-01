# DISPERSAL SIMULATION FUNCTION ------------------------------------------------

setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")

# load packages: ====
library(terra)
library(dplyr)
library(sf)
library(gridprocess) # devtools::install_github("ethanplunkett/gridprocess")
# library(mltools) # i think is obsolete.
library(purrr)
library(mirai)

# read other functions: ====
# dispersal() function:
source("code/PredictiveAliens-Model_git/[function] parallel dispersal function.R") 

# helper function to convert SDM outputs to gridprocess-usable resistance matrices:
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] make resistance matrices.R")

# helper function to remove duplicated records:
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] remove duplicated occurrence records.R")

# st_erase():
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] st_erase.R")
#
#
#
#
#

# MYOCASTOR COYPUS -------------------------------------------------------------
mask.thresh <- 450

## data preparation ------------------------------------------------------------
### native and non.native areas ------------------------------------------------
# Info from Manuela's Database:
# natives are left out here.
non.native <- c(
  "Albania",
  "Austria",
  "Belarus",
  "Belgium",
  "Bulgaria",
  "Croatia",
  "Czechia",
  "Denmark",
  "Finland",
  "France",
  "Germany",
  "Greece",
  "Hungary",
  #"Ireland",
  "Italy",
  "Latvia",
  "Luxembourg",
  "Netherlands",
  "Norway",
  "Portugal",
  "Poland",
  "Romania",
  "San Marino",
  "Sardinia",
  "Serbia",
  "Sicily",
  "Slovakia",
  "Slovenia",
  "Spain",
  "Sweden",
  "Switzerland",
  "Slovenia",
  "Turkey",
  "Ukraine",
  #"United Kingdom",
  "Estonia",
  "Lithuania",
  "Bosnia and Herzegovina",
  "Montenegro",
  "Kosovo",
  "North Macedonia",
  "Liechtenstein",
  "Andorra",
  "Moldova"
) 

gadm <- st_read("data/environmental data/world_gadm_410-levels.gpkg", 
                  layer = "ADM_0") %>%
  st_make_valid() %>%
  dplyr::filter(COUNTRY %in% c(non.native))

ref.raster <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/myocastor coypus/myo.coy.biomod.ensemble.tif") |>
  mean(na.rm = TRUE) %>%
  aggregate(fact = 2, 
            fun = "mean",
            na.rm = TRUE, 
            cores = 10)

sdm <- ref.raster # keep for later plotting if wanted

# presence of waterbodies, binary, resampled to 0 - 1:
water.r <- rast("data/environmental data/waterways.raster.tiff") %>%
  project(ref.raster, threads = TRUE) %>%
  resample(ref.raster, threads = TRUE)%>%
  mask(ref.raster, 
       inverse = FALSE)

# share of permanent waterbodies, not adding much information.
# water <- rast("data/environmental data/global landcover classes/PROBAV_LC100_global_v3.0.1_2019-nrt_PermanentWater-CoverFraction-layer_EPSG-4326.tif")%>%
#   project(ref.raster, threads = TRUE) %>%
#   resample(ref.raster, threads = TRUE) %>%
#   mask(ref.raster, inverse = FALSE)
# water <- ((water - minmax(water)[1]) / (minmax(water)[2] - minmax(water)[1])) * (1000 - 1) + 1
# ref.water <- ref.raster + water

ref.raster <- mean(ref.raster, (water.r *1000), na.rm = TRUE)
ref.raster <- ((ref.raster - minmax(ref.raster)[1]) / (minmax(ref.raster)[2] - minmax(ref.raster)[1])) * (1000 - 1) + 1

### occurrence data (anna & gbif) ----------------------------------------------
a.s.rec <- st_read("data/species occurrence data/myocastor coypus/nutria_occurrence_records_1980_2018 anna schertler.gpkg")###
points <- st_centroid(a.s.rec) %>% 
  st_transform("epsg:4326")

points.add <- tibble(myocastor = 1,
                     longitude = st_coordinates(points)[,1],
                     latitude = st_coordinates(points)[,2],
                     year = points$year) %>% 
  na.omit()

myo.coy.all <- dplyr::bind_rows(#myo.coy, 
                                points.add)
myo.coy.xy <- st_as_sf(myo.coy.all,
                       coords = c("longitude", "latitude"),
                       crs = 4326)

myo.coy.xy <- st_intersection(myo.coy.xy,
                              gadm)

myo.coy.xy.ini <- 
  one.rec.per.grid.cell(
    ref.raster = ref.raster,
    occurences = cbind(
      lon = st_coordinates(dplyr::filter(myo.coy.xy, year <= 1990))[,1],
      lat = st_coordinates(dplyr::filter(myo.coy.xy, year <= 1990))[,2]
    )
  ) %>%
  na.omit() %>%
  as_tibble() %>%
  st_as_sf(coords = c("x", "y"),
           crs = 4326)

myo.coy.xy.2000 <- 
  one.rec.per.grid.cell(
    ref.raster = ref.raster,
    occurences = cbind(
      lon = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2000))[,1],
      lat = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2000))[,2]
    )
  ) %>%
  na.omit() %>%
  as_tibble() %>%
  st_as_sf(coords = c("x", "y"),
           crs = 4326)

myo.coy.xy.2010 <- 
  one.rec.per.grid.cell(
    ref.raster = ref.raster,
    occurences = cbind(
      lon = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2010))[,1],
      lat = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2010))[,2]
    )
  ) %>%
  na.omit() %>%
  as_tibble() %>%
  st_as_sf(coords = c("x", "y"),
           crs = 4326)

myo.coy.xy.2020 <- 
  one.rec.per.grid.cell(
    ref.raster = ref.raster,
    occurences = cbind(
      lon = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2020))[,1],
      lat = st_coordinates(dplyr::filter(myo.coy.xy, year <= 2020))[,2]
    )
  ) %>%
  na.omit() %>%
  as_tibble() %>%
  st_as_sf(coords = c("x", "y"),
           crs = 4326)

### read SDM map & make resistance raster for gridprocess::rawpsread() ---------
names(ref.raster) <- "layer"
ref.raster <- terra::mask(ref.raster, 
                          vect(gadm))

i.mask <- ref.raster
i.mask[i.mask != 0] <- 1

# water.r <- mask(water.r, 
#                       i.mask, 
#                       inverse = FALSE)

res.m <- make.res.raster(input.r = ref.raster, # which raster should be converted?
                         aggregation = 1, #gbm.r is already aggregated!
                         suitability.threshold = mask.thresh, # habitat suitability threshold for establishment.
                         conversion = c(1,1.5,2), # conversion exponents.
                         min.res = 1, # minimum value of scale of resistance
                         max.res = 1000 # maximum value of scale of resistance. here: scale is 1 to 1000.
)

# the sdm map is averaged with the waterbodies to make dispersal easier for myocastor. however, suitability mask has to be obtained from the original suitability map
mask <- which.lyr(sdm[[1]] <= mask.thresh) %>% # gets a spatraster that has only cells where the suitability is equal or below the mask.thresh, this will be used as unsuitability mask in the dispersal function
  cells() 

#mask <- res.m$mask
for(i.m in 1: length(res.m$m.names)) {
  assign(res.m$m.names[i.m], res.m$m[[i.m]])
}
#
#
#


#
#
#
### plot to check if all data align and see what they look like. ---------------
plot(sdm)
plot(myo.coy.xy.ini[, 1],
     add = TRUE ,
     col = "black",
     pch = 19)
plot(myo.coy.xy[, 1],
     add = TRUE,
     col = "red",
     pch = 19)
#
#
#

#
#
#
### read in urban areas --------------------------------------------------------
nodes <- st_read("data/environmental data/eur.urban.areas.gpkg", 
                 layer = "GHS.29.10.2025.points")
nodes <- nodes[lengths(st_intersects(nodes, gadm)) > 0, ] # crop the nodes to the area of interest to reduce computing time and avoid errors when they lead out of the cropped rasters
# no need to use gadm.2, all are here

# added:
nodes$suit <- NA
for(i in 1: nrow(nodes)){
  nodes$suit[i] <- mean(terra::extract(ref.raster, 
                                       vect(st_buffer(nodes[i,], 5000)))[,2], na.rm = T)
}
nodes <- dplyr::filter(nodes, suit > mask.thresh)
#
#
#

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
eu.link.IDs <- eu.links[lengths(st_intersects(eu.links, gadm)) > 0, ]$link.id
eu.links <- eu.links %>% dplyr::filter(link.id %in% eu.link.IDs)

eu.links.geom <- eu.links # to save it with geometries for later plotting
eu.links <- st_drop_geometry(eu.links) # geometries not needed for use in the dispersal() function.
#
#
#



#
#
#
### define input ---------------------------------------------------------------
empty.r <- ref.raster 
empty.r[!is.na(empty.r)] <- 0 # create empty raster with no connections or anything

ini.dist.r <- empty.r %>% 
  terra::mask(vect(st_buffer(dplyr::filter(myo.coy.xy, year <= 1990), 10000)),
              updatevalue = 1,
              inverse = TRUE)

# ref.dist.r <- c(ini.dist.r,
#                 terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(myo.coy.xy, year <= 2000), 10000)), updatevalue = 1, inverse = TRUE),
#                 terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(myo.coy.xy, year <= 2010), 10000)), updatevalue = 1, inverse = TRUE),
#                 terra::mask(ini.dist.r, vect(st_buffer(dplyr::filter(myo.coy.xy, year <= 2020), 10000)), updatevalue = 1, inverse = TRUE)
# )
# names(ref.dist.r) <- c("ref.1990",
#                        "ref.2000",
#                        "ref.2010",
#                        "ref.2020")
# writeRaster(ref.dist.r, "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/myocastor coypus/myo.coy.ref.dist.r.tif", 
#             overwrite = TRUE)

ref.dist.r <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/myocastor coypus/myo.coy.ref.dist.r.tif")

nodes$occ <- terra::extract(ini.dist.r, vect(nodes))[,2]
ini.nodes <- nodes %>% 
  dplyr::filter(occ == 1)
ini.nodes <- ini.nodes$ID
#
#
#

### run function ---------------------------------------------------------------
ext(ref.dist.r) == ext(empty.r)
ext(ref.raster) == ext(empty.r)


ini.nodes <-  ini.nodes
spread.val <- 1000

time.steps <- 30
thresh.disp.factor <- 0.1

min.tr <- quantile(eu.links$predicted, probs = c(.99), na.rm = TRUE)[[1]] # probs defines which quantile of the traffic volumes is used as minimum traffic value that filter or paths which are used in the traffic network.
max.dist <- quantile(distances, probs = c(0.99), na.rm = TRUE)[[1]] # irrelevant anyways if net.spread = FALSE, paths in the network longer than this will not be used, in meter.

values(ref.raster) <- 0


## run function ----------------------------------------------------------------
out <- par.dispersal(
  land.spread = TRUE,
  net.spread = FALSE,
  spread.val = spread.val,
  thresh.disp.factor = thresh.disp.factor, 
  time.steps = time.steps,
  dist.ini = myo.coy.xy.ini,
  ini.nodes = ini.nodes,
  gbm.r.inv = power.2,
  name.gbm.r.inv = "power.2",
  
  ref.raster = ref.raster,
  result.r = ref.raster,
  ref.dist.r = ref.dist.r,
  
  plot.result = TRUE, 
  sample.nodes.from.raster = TRUE,
  unsuitability.mask = mask,
  min.tr = min.tr,
  max.dist = max.dist,
  cores = 15
)

plot.e <- c(-12.4, 35, 33.15, 65)
plot(crop(out[[4]][[30]], plot.e))

ini.dist.r <- crop(ini.dist.r, plot.e)
out[[1]] <- mask(out[[1]], empty.r) %>%
  crop(plot.e)
out[[4]] <- mask(out[[4]], empty.r) %>%
  crop(plot.e)
ref.dist.r <- crop(ref.dist.r, plot.e)

par(mfrow = c(2,2))
plot(ini.dist.r,  
     main = "initial distribution", 
     background = "darkgrey")
plot(out[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "transformation ²"), 
     background = "darkgrey")
plot(out[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "ini.points = green ;",
       "\nreached ua (sim.) = red"), 
     background = "darkgrey")
plot(myo.coy.xy.ini, add = TRUE, col = "green") # starting points
#plot(out[[2]], add = TRUE, col = "red") # reached ua
plot(ref.dist.r[[length(names(ref.dist.r))]], 
     #main = "final reference distribution", 
     background = "darkgrey",
     pax = list(retro = TRUE),
     legend = FALSE)
out[[3]]



#
#
#
###
# end myocastor
###
###
###
###

empty.sdm <- sdm
empty.sdm[!is.na(empty.sdm)] <- 0 # create empty raster with no connections or anything
empty.sdm <- crop(empty.sdm, plot.e)


par(mfrow = c(1,1))
plot(mask(empty.sdm, clamp(ini.dist.r,
                           lower = 1, 
                           upper = 1,
                           values = FALSE),
          updatevalue = 1,
          inverse = TRUE),  
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)
plot(mask(empty.sdm, clamp(out[[1]],
                           lower = 1, 
                           upper = 1,
                           values = FALSE),
          updatevalue = 1,
          inverse = TRUE), 
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)
plot(mask(empty.sdm, clamp(ref.dist.r[[length(names(ref.dist.r))]],
                           lower = 1, 
                           upper = 1,
                           values = FALSE),
          updatevalue = 1,
          inverse = TRUE), 
     background = "darkgrey",
     pax = list(retro = TRUE,
                cex.axis = 2),
     legend = FALSE)


