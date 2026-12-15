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
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] make resistance matrices.R")

# helper function to remove duplicated records:
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] remove duplicated occurrence records.R")

# st_erase():
source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] st_erase.R")

source("code/PredictiveAliens-Model_git/[function] parallel dispersal function v2.R") 
traffic.m.exp <- readRDS("data/traffic data/all.traffic.matrix.exp.RDS")

#
#
#
#
#

# TAPINOMA MAGNUM --------------------------------------------------------------
## data preparation ------------------------------------------------------------
# area of interest (the smaller the faster):
e <- ext(c(
  -12,
  26,
  36,
  54
))

mask.thresh = 550

ref.raster <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/tapinoma magnum/tap.mag.biomod.ensemble.tif") |>
  mean(na.rm = TRUE)

sdm <- ref.raster
names(ref.raster) <- "layer"

ref.raster <- crop(ref.raster, e)

empty.r <- ref.raster
empty.r[!is.na(empty.r)] <- 0 # create empty raster with no connections or anything, is used in dispersal function to make the result raster

### native and non.native areas ------------------------------------------------
# Info from Manuela's Database:
native <- c("Corse", 
            "Italy", 
            "Sardegna", 
            "Sicily"
) 

non.native <- c("Belgium",
                "France",
                "Germany",
                "Netherlands",
                "Slovenia",
                "Switzerland")

pot.countries <- c( # these are potential countries
  "Portugal",
  "United Kingdom",
  "Ireland",
  "Norway",
  "Sweden",
  "Finland",
  "Estonia",
  "Latvia",
  "Lithuania",
  "Poland",
  "Czechia",
  "Austria",
  "Croatia",
  "Greece",
  "Slovenia",
  "San Marino",
  "Bosnia and Herzegovina",
  "Serbia",
  "Montenegro",
  "Albania",
  "Bulgaria",
  "Romania",
  "Ukraine",
  "Moldova",
  "Belarus",
  "Luxembourg",
  "Denmark",
  "Turkey",
  "Hungary",
  "Iceland",
  "Sicily",
  "Slovakia",
  "Kosovo",
  "North Macedonia",
  "Montenegro",
  "Andorra"
)
# "Azerbaijan" left out because no data available, majority in Europe

# filter with GADM instead of years => most records are from after 2010, even in the native region so I try here with regional separation, not temporal
gadm.0 <- sf::st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_0")
gadm.0.native <- gadm.0 %>%
  dplyr::filter(COUNTRY %in% native)
gadm.0.n.native <- gadm.0 %>%
  dplyr::filter(COUNTRY %in% non.native)
gadm.0.pot <- gadm.0 %>%
  dplyr::filter(COUNTRY %in% pot.countries)

gadm.1 <- st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_1")
gadm.1.native <- gadm.1 %>%
  dplyr::filter(NAME_1 %in% native)
gadm.1.n.native <- gadm.1 %>%
  dplyr::filter(NAME_1 %in% non.native)
gadm.1.pot <- gadm.1 %>%
  dplyr::filter(COUNTRY %in% pot.countries)

gadm.1.add <- gadm.1 %>% dplyr::filter(
  COUNTRY %in% c("North Macedonia" , "Moldova", "Montenegro", "Cyprus") | # are not in gadm.2 level.....
    NAME_1 == "Kaliningrad"
) 

gadm.2 <- st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_2") %>%
  dplyr::filter(COUNTRY %in% c(native, non.native, pot.countries))
gadm.2 <- dplyr::bind_rows(gadm.2, gadm.1.add)
gadm.2.native <- gadm.2 %>%
  dplyr::filter(COUNTRY %in% native)
gadm.2.n.native <- gadm.2 %>%
  dplyr::filter(COUNTRY %in% non.native)
gadm.2.ref <- gadm.2
gadm.2.pot <- gadm.2 %>%
  dplyr::filter(COUNTRY %in% pot.countries)

gadm.3 <- st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_3") %>%
  dplyr::filter(COUNTRY %in% c(native, non.native, pot.countries))
gadm.3 <- dplyr::bind_rows(gadm.3, gadm.1.add)


### occurrence data from B. Seifert --------------------------------------------
# transform excel data into a shapefile.
tapintro <- readxl::read_excel("data/species occurrence data/tapinoma magnum/TAPINTRO [Seifert].xlsx")
tapinoc <- readxl::read_excel("data/species occurrence data/tapinoma magnum/TAPINO_C [Seifert].xlsx") %>%
  dplyr::filter(HYP == "magn")

tap <- bind_rows(tapinoc, tapintro)

comp <- tibble(
  tap.mag = "tapinoma magnum",
  x = tap$LON,
  y = tap$LAT,
  year = tap$YEAR
) %>%
  na.omit()
comp$x <- as.numeric(comp$x)
comp$y <- as.numeric(comp$y)

### occurrence data from Destour et al 2024 ------------------------------------
des <- data.table::fread("data/species occurrence data/tapinoma magnum/tapinoma [Destour et al 2024].csv") |>
  dplyr::filter(Species == "T. magnum")
des <- tibble(
  tap.mag = "tapinoma magnum",
  x = des$longitude,
  y = des$latitude,
  year = des$`earliest sample date`)
comp <- rbind(comp, des)

# antmap data:
dist.rec.am <- readxl::read_xlsx("data/species occurrence data/tapinoma magnum/records tapinoma magnum [antmaps].xlsx")
dist.rec.am <- tibble(
  tap.mag = "tapinoma magnum",
  x = dist.rec.am$dec_lon,
  y = dist.rec.am$dec_lat,
  year = dist.rec.am$`Year Collection`
) %>%
  na.omit()

dist.rec.am$x <- as.numeric(dist.rec.am$x)
dist.rec.am$y <- as.numeric(dist.rec.am$y)
dist.rec.am[370, 2] <- -3.36354 # correct this weird conversion error.

comp <- rbind(comp, dist.rec.am)
comp <- st_as_sf(comp, coords = c("x", "y"), crs = 4326)

# make b. seiferts initial distribution ====
# italy and part of mediterranean coastline.
italy <- gadm.0 %>% 
  dplyr::filter(COUNTRY %in% c("Italy", "San Marino"))
med.coast <- st_read("data/species occurrence data/tapinoma magnum/med.coast.gpkg") %>% 
  st_buffer(10000)
italy <- st_union(italy, med.coast)
italy.e <- st_bbox(italy)
italy.e[4] <- 44.5 # set to max latitude 45° (according to Seifert)

# restrict the altitudinal range of t. magnum.
# in the SDM elevation did not play a role, but there is this limit:
# The altitudinal distribution of 122 nest sites is 134 ± 211 [-15, 1509] m with 97% of the findings made below 600 m. One outlier at 1509m altitude (Seifert et al. 2024)
elev.mask <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") %>%
  resample(ref.raster) %>%
  crop(vect(e)) %>%
  mask(vect(e), inverse = FALSE) %>%
  clamp(lower = -Inf, upper = 600, values = FALSE) 


# this is the initial distribution of T. magnum according to b. seifert:
ini.dist.seifert <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") %>%
  resample(ref.raster) %>%
  crop(vect(italy)) %>%
  mask(vect(italy), inverse = FALSE) %>%
  crop(ext(italy.e)) %>%
  mask(ext(italy.e), inverse = FALSE) %>%
  mask(ext(c(7.4, 
             10.6, 
             38.4, 
             41.74)), inverse = TRUE) %>% 
  clamp(lower = -Inf, upper = 400, values = FALSE)
ini.dist.seifert <- resample(ini.dist.seifert, empty.r)

# adjust for the dispersal function below:
ini.dist.r <- mask(empty.r, 
                   ini.dist.seifert, 
                   updatevalue = 1, 
                   inverse = TRUE)
ini.dist.r <- mask(ini.dist.r, empty.r) # has to do this again because otherwise there are some mini islands or so in the sea which will not occur later in the data and mess up everything else

# get coordinates of cells in which t. magnum is found.
# random subset of these will be used in spread simulation as starting points:
ini.cells <- xyFromCell(ini.dist.r, 
                        cells(ini.dist.r, 1)[[1]])

tap.mag.ini <- tibble(tap.mag = "tapinoma magnum",
                      lon = ini.cells[,1],
                      lat = ini.cells[,2])
tap.mag.ini <- st_as_sf(tap.mag.ini, 
                        coords = c("lon", "lat"), 
                        crs = 4326)
#
#
#
#

#
#
#
### read SDM map & make resistance raster for gridprocess::rawpsread() ---------
# biomod2, gbm = boosted regression trees, variables are in the file name (merraclim database):
# BIO1: Annual Mean Temperature
# BIO10: Mean Temperature of Warmest Quarter
# BIO11: Mean Temperature of Coldest Quarter
# BIO13: Precipitation of Wettest Month
# BIO14: Precipitation of Driest Month
# LC = copernicus land-cover classes
# pop.density = population density raster (copernicus GHS)
ini.cells
ref.raster.NA <- which.lyr(is.na(ref.raster[[1]])) %>% # 
  cells()

ref.raster <- terra::mask(ref.raster, 
                     elev.mask, 
                     updatevalue = 0.00,
                     inverse = FALSE) 

# ini.dist.mask <- ini.dist.r
# ini.dist.mask <- clamp(ini.dist.mask, 
#                        lower = 1, 
#                        upper = 1, 
#                        values = FALSE)
# 
# ref.raster <- ref.raster %>% terra::mask(ini.dist.mask, 
#                                updatevalue = max(values(ref.raster), na.rm = TRUE), # make the regions where the species orrurs suitable.
#                                inverse = TRUE)



ref.raster[ref.raster.NA] <- NA
# use other tapinoma species as barriers ====
other.ants <- readxl::read_xlsx("data/species occurrence data/tapinoma magnum/dari_iber_magn [Seifert].xlsx") %>% 
  dplyr::filter(HYP != "magnum")
o.a.xy <- st_as_sf(other.ants, coords = c("LON", "LAT"), crs = 4326)
t.ibericum <- data.table::fread("data/species occurrence data/tapinoma magnum/T. ibericum [gbif].csv")
t.ibericum <- tibble(species = "t.ibericum", 
                     lat = t.ibericum$decimalLatitude,
                     lon = t.ibericum$decimalLongitude) %>%
  na.omit() %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

t.darioi <- data.table::fread("data/species occurrence data/tapinoma magnum/T. darioi [gbif].csv")
t.darioi <- tibble(species = "t.darioi", 
                   lat = t.darioi$decimalLatitude,
                   lon = t.darioi$decimalLongitude) %>%
  na.omit() %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

ref.raster <- terra::mask(ref.raster,
                     vect(st_buffer(o.a.xy, 10000)), 
                     updatevalue = 0, 
                     inverse = TRUE)
ref.raster <- terra::mask(ref.raster,
                     vect(st_buffer(t.darioi, 10000)), 
                     updatevalue = 0, 
                     inverse = TRUE)
ref.raster <- terra::mask(ref.raster,
                     vect(st_buffer(t.ibericum, 10000)), 
                     updatevalue = 0, 
                     inverse = TRUE)

#
#
#
#
#

res.m <- make.res.raster(input.r = ref.raster, # which raster should be converted?
                         aggregation = 1, #gbm.r is already aggregated!
                         suitability.threshold = mask.thresh, # habitat suitability threshold for establishment.
                         conversion = c(1,1.5,2,3,3.5,4,5), # conversion exponents.
                         min.res = 1, # minimum value of scale of resistance
                         max.res = 1000 # maximum value of scale of resistance. here: scale is 1 to 1000.
)


mask <- res.m$mask

for(i.m in 1:length(res.m$m.names)) {
  assign(res.m$m.names[i.m], res.m$m[[i.m]])
}


#
#
#
### read in urban areas --------------------------------------------------------
nodes <- st_read("data/environmental data/eur.urban.areas.gpkg", 
                 layer = "GHS.29.10.2025.points")
nodes <- nodes[lengths(st_intersects(nodes, st_transform(st_as_sf(vect(e, crs = "EPSG:4326")), st_crs(nodes)))) > 0, ]# crop the nodes to the area of interest to reduce computing time and avoid errors when they lead out of the cropped rasters

nodes$suit <- NA
for(i in 1: nrow(nodes)){
  nodes$suit[i] <- mean(terra::extract(ref.raster, vect(st_buffer(nodes[i,], 2000)))[,2], na.rm = T)
}
nodes <- dplyr::filter(nodes,
                       suit >= mask.thresh)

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

eu.links.geom <- eu.links # to save it with geometries for later plotting
eu.links <- st_drop_geometry(eu.links) # geometries not needed for use in the dispersal() function.
#
#
#



#
#
#
### define input ---------------------------------------------------------------
set.seed(123)
save.tap.mag.ini <- tap.mag.ini
tap.mag.ini <- save.tap.mag.ini[sample(1:nrow(save.tap.mag.ini), 200),]

# native.dist.r <- empty.r %>%
#   terra::mask(vect(st_buffer(tap.mag.ini, 1000)), 
#               updatevalue = 1, 
#               inverse = TRUE)

native.dist.r <- ini.dist.r

ref.dist.r <- c(terra::mask(native.dist.r, vect(st_buffer(dplyr::filter(comp, year <= 2013), 10000) ), updatevalue = 1, inverse = TRUE),
                terra::mask(native.dist.r, vect(st_buffer(dplyr::filter(comp, year <= 2019), 10000) ), updatevalue = 1, inverse = TRUE),
                terra::mask(native.dist.r, vect(st_buffer(dplyr::filter(comp, year <= 2025), 10000) ), updatevalue = 1, inverse = TRUE)
)
names(ref.dist.r) <- c("2013.10km", "2019.10km", "2025.10km")

acc.vect <- st_union(st_buffer(comp[, 1], 150000)) #acc.vect = accuracy vector, in meter, inside this area, accuracy is calculated. time.steps * resolution (or aggregation) * 1000 to make it in km
ref.dist.r.restr <- terra::mask(ref.dist.r, vect(acc.vect))
# plot(ref.dist.r.restr)

names(ref.dist.r.restr) <- c("2013.10km.150km.radius", 
                             "2019.10km.150km.radius", 
                             "2025.10km.150km.radius")

ref.dist.r <- c(ref.dist.r, ref.dist.r.restr)

ini.nodes <- nodes %>%
  dplyr::filter(gc_ucn_mai_2025 %in% c(nodes[lengths(st_intersects(nodes, tap.mag.ini)) > 0, ]$gc_ucn_mai_2025)) 
# nodes which overlap with the known initial distribution are used as ini.nodes (i.e. initial nodes)

add.nodes <- tibble(
  ID = nodes$ID,
  is.occupied = terra::extract(native.dist.r, vect(nodes), ID = FALSE)[[1]]
) # nodes which lie within the known distributional range are added (number of added nodes depends on the buffer used above to make this raster)
add.nodes <- add.nodes %>%
  dplyr::filter(is.occupied > 0)
ini.nodes <- unique(c(ini.nodes$ID, add.nodes$ID))

traffic.m.exp <- readRDS("data/traffic data/all.traffic.matrix.exp.RDS")

agg.acc.fact <-  1 # how much should the result and reference raster be aggregated to calculate the accuracy?
acc.vect <- st_union(st_buffer(comp[, 1], 300000)) #acc.vect = accuracy vector, in meter, inside this area, accuracy is calculated.
ext(ref.dist.r) == ext(empty.r) # check if data match.

spread.val <- 1500 # budget for spread used in gridprocess::rawspread()
thresh.disp.factor <- .2 # threshold which has to be reached in a cell to be treated as occupied/presence
time.steps <- 50 # how many consecutive iterations?
q.tr <- .4
min.tr <- quantile(traffic,
                   probs = c(q.tr), na.rm = TRUE)[[1]] # probs defines which quantile of the traffic volumes is used as minimum traffic value that filter or paths which are used in the traffic network.
#min.tr <- 0.3288
q.dist <- .85
max.dist <- quantile(distances, 
                     probs = c(q.dist), 
                     na.rm = TRUE)[[1]] # paths in the network longer than this will not be used, in meter.
#max.dist <- 1843406 # q between .999 and .9991
#
#
#

#
#
#
## run function ----------------------------------------------------------------
out <- par.dispersal.v2(
  land.spread = TRUE,
  net.spread = TRUE,
  
  dist.ini = tap.mag.ini,
  spread.val = spread.val,
  thresh.disp.factor = thresh.disp.factor, 
  ini.nodes = ini.nodes,
  
  ref.raster = empty.r,
  result.r = empty.r,
  gbm.r.inv = get("power.3"),
  name.gbm.r.inv = "power.3",
  
  time.steps = time.steps,
  ref.dist.r = ref.dist.r,
  
  sample.nodes.from.raster = TRUE,
  min.tr = min.tr,
  max.dist = max.dist,
  
  unsuitability.mask = mask, 
  traffic.m = traffic.m.exp, 
  propagule.pressure.threshold = 900,
  decay = .01,
  
  plot.result = TRUE,
  cores = 15
)


par(mfrow = c(2,2))
plot(native.dist.r, 
     main = "initial distribution", 
     background = "darkgrey")
plot(out[[1]], 
     main = paste0(
       "s.v:", spread.val, "; ",
       "init: 1;",
       "\nmin.tr:", q.tr, "; ",
       "max.dist:", q.dist, "km; ",
       "t.s:", time.steps, ";",
       "\nt.d.f:", thresh.disp.factor, "; ",
       "transf.:", 2,
       " suit.t:", mask.thresh ), 
     background = "darkgrey")
plot(out[[1]], 
     main = paste(
       "s.v =", spread.val, ";",
       "init = 1;",
       "t.s =", time.steps, ";",
       "\nt.d.f =", thresh.disp.factor, ";",
       "ini.points = green ;",
       "\nreached ua (sim.) = red"), 
     background = "darkgrey")
plot(tap.mag.ini, add = TRUE, col = "green") # starting points
plot(dplyr::filter(nodes, ID %in% c(out[[2]])), add = TRUE, col = "red", pch = 19)
plot(ref.dist.r[[3]],
     main = "final reference distribution",
     background = "darkgrey")

plot(out[[4]][[50]])


empty.sdm <- ref.dist.r[[1]]
empty.sdm[!is.na(empty.sdm)] <- 0
empty.sdm[is.na(empty.sdm)] <- 0
empty.sdm <- mask(empty.sdm, vect(gadm.0))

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
plot(mask(empty.sdm, clamp(out[[4]][[length(names(out[[4]]))]],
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
