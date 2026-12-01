# rationale: Prima et al. (2024) https://doi.org/10.1111/2041-210X.14444
# also consider Eichenberg et al (2021) https://onlinelibrary.wiley.com/doi/abs/10.1111/gcb.15447 for environmental variables

# use Copernicus data (Corine Land Cover, Small Woody Features, water bodies)
# merraclim for environmental variables
# merraclim legend:
# BIO1: Annual Mean Temperature
# BIO2: Mean Diurnal Range
# BIO3: Isothermality
# BIO4: Temperature Seasonality
# BIO5: Max Temperature of Warmest Month
# BIO6: Min Temperature of Coldest Month
# BIO7: Temperature Annual Range
# BIO8: Mean Temperature of Wettest Quarter
# BIO9: Mean Temperature of Driest Quarter
# BIO10: Mean Temperature of Warmest Quarter
# BIO11: Mean Temperature of Coldest Quarter
# BIO12: Annual Precipitation
# BIO13: Precipitation of Wettest Month
# BIO14: Precipitation of Driest Month
# BIO15: Precipitation Seasonality
# BIO16: Precipitation of Wettest Quarter
# BIO17: Precipitation of Driest Quarter
# BIO18: Precipitation of Warmest Quarter
# BIO19: Precipitation of Coldest Quarter


# load packages and set wd ====
library(terra)
library(biomod2)
library(PresenceAbsence)
library(dplyr)
library(sf)

setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")

source("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/code/PredictiveAliens-Model_git/[function] remove duplicated occurrence records.R")

# eur <- c(
#   "Albania",
#   "Austria",
#   "Belarus",
#   "Belgium",
#   "Bulgaria",
#   "Croatia",
#   "Czechia",
#   "Denmark",
#   "Finland",
#   "France",
#   "Germany",
#   "Greece",
#   "Hungary",
#   "Ireland",
#   "Italy",
#   "Latvia",
#   "Luxembourg",
#   "Netherlands",
#   "Norway",
#   "Portugal",
#   "Poland",
#   "Romania",
#   "San Marino",
#   "Sardinia",
#   "Serbia",
#   "Sicily",
#   "Slovakia",
#   "Slovenia",
#   "Spain",
#   "Sweden",
#   "Switzerland",
#   "Slovenia",
#   "Turkey",
#   "Ukraine",
#   "United Kingdom",
#   "Estonia",
#   "Lithuania",
#   "Bosnia and Herzegovina",
#   "Montenegro",
#   "Kosovo",
#   "North Macedonia",
#   "Liechtenstein",
#   "Andorra",
#   "Moldova"
# )
# 

# eur.gadm.0 <- st_read("data/environmental data/gadm.0.europe.gpkg") %>% st_union() %>% st_buffer(0)
# SA.e <- st_as_sf(vect(ext(c(-84.1721606112516, -32.276910876499, -59.8466325050194, -7.92306014365003))))
# eur.e <- st_as_sf(vect(ext(c(-21.2896168995198, 59.0765066492929, 20.9862047553911, 75.0098742493879))))
# geo.area <- rbind(SA.e, eur.e)
# st_crs(geo.area) <- st_crs(eur.gadm.0)
# st_write(geo.area,
#          "data/environmental data/myocastor.training.area.eur.SA.gpkg")
geo.area <- st_read("data/environmental data/myocastor.training.area.eur.SA.gpkg")
geo.area <- geo.area[2,]

# read and process distr data ====
# gbif:
myo.coy <- read.csv("data/species occurrence data/myocastor coypus/M coypus gbif 05112026.csv", sep = "\t") %>%
  dplyr::filter(basisOfRecord %in% c("HUMAN_OBSERVATION", 
                                     "LIVING_SPECIMEN", 
                                     "OBSERVATION")) %>%
  dplyr::filter(year >= 1970) %>%
  dplyr::filter(coordinateUncertaintyInMeters <= 10000)

myo.coy <- tibble(
  myocastor = 1,
  longitude = myo.coy$decimalLongitude,
  latitude = myo.coy$decimalLatitude,
  year = myo.coy$year
) %>%
  na.omit()

# add Anna's data:
a.s.rec <- st_read("data/species occurrence data/myocastor coypus/nutria_occurrence_records_1980_2018 anna schertler.gpkg")###

points <- st_centroid(a.s.rec) %>%
  st_transform("epsg:4326")

# make decadal:
points$dec <- points$year
points$dec[points$dec <= 1990] <- 1990
points$dec[points$dec <= 2000 & points$dec > 1990] <- 2000
points$dec[points$dec <= 2010 & points$dec > 2000] <- 2010
points$dec[points$dec <= 2020 & points$dec > 2010] <- 2020

# convert polygons to points:
points.c <- st_coordinates(points)
points <- tibble(
  myocastor = 1,
  longitude = points.c[, 1],
  latitude = points.c[, 2],
  year = points$year
)

myo.coy <- bind_rows(points, 
                     myo.coy)

# reduce to one record per grid cell:
coords.matrix <- one.rec.per.grid.cell(
  ref.raster = rast(
    "data/environmental data/merraclim 2_5m_mean_00s/2_5m_mean_00s_bio1.tif"
  ),
  occurences = cbind(lon = myo.coy$longitude, lat = myo.coy$latitude)
) %>%
  na.omit()

myo.coy.xy <- st_as_sf(as_tibble(coords.matrix),
                       coords = c("x", "y"),
                       crs = 4326)

# slice into decades (for reference later....):
myo.coy <- myo.coy %>% dplyr::filter(year > 1961)
myo.coy.70 <- myo.coy %>% dplyr::filter(year <= 1970)
myo.coy.80 <- myo.coy %>% dplyr::filter(year > 1970 & year <= 1980)
myo.coy.90 <- myo.coy %>% dplyr::filter(year > 1980 & year <= 1990)
myo.coy.00 <- myo.coy %>% dplyr::filter(year > 1990 & year <= 2000)
myo.coy.10 <- myo.coy %>% dplyr::filter(year > 2000 & year <= 2010)
myo.coy.20 <- myo.coy %>% dplyr::filter(year > 2010 & year <= 2020)
myo.coy.25 <- myo.coy %>% dplyr::filter(year > 2020 & year <= 2025)

# geographic extent ====
# geo.area <- st_buffer(myo.coy.xy, 800000)  # with this large training area it is impossible to build a meaningful model. perhaps too much niche unfilling in non-native areas?
# geo.area <- st_union(geo.area)

# geo.area <- st_read("data/environmental data/myocastor.training.area.eur.SA.gpkg") # try with this one: native range (south america) and european.

# read and process environmental data: ====
mcl <- list.files("data/environmental data/merraclim 2_5m_mean_00s",
                  full.names = TRUE)

mc.stack <- rast(mcl[c(12, 16, 2, 7, 9, 3)])
mc.stack <- mc.stack %>%
  crop(vect(st_transform(geo.area, st_crs(mc.stack)))) %>%
  mask(vect(st_transform(geo.area, st_crs(mc.stack))), inverse = FALSE)
names(mc.stack) <- c("T.mean.diurn.range", 
                     "T.min.cold.month",
                     "T.mean.warm.q", 
                     "prec.seas", 
                     "prec.dry.q", 
                     "T.mean.cold.q") 
# BIO2: Mean Diurnal Range
# BIO6: Min Temperature of Coldest Month
# BIO10: Mean Temperature of Warmest Quarter
# BIO15: Precipitation Seasonality
# BIO17: Precipitation of Driest Quarter
# BIO11: Mean Temperature of Coldest Quarter

LC.l <- list.files("data/environmental data/global landcover classes",
                   full.names = TRUE)

LC.stack <- rast(LC.l[c(
  4, #Crops-CoverFraction-layer
  6, #Grass-CoverFraction
  8, #PermanentWater-CoverFraction
  9, # SeasonalWater-CoverFraction
  10)]) %>% #Tree-CoverFraction
  crop(vect(geo.area)) %>%
  mask(vect(geo.area), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]])
names(LC.stack) <- c("LC.crops.share",
                    "LC.grass.share",
                    "LC.perm.water.share",
                    "LC.seas.water.share",
                    "LC.tree.share")
# Lebensraumbeschreibung (https://www.jagdverband.de/zahlen-fakten/tiersteckbriefe/nutria-myocastor-coypus):
# • Gewässer mit Röhrichtsäumen, bevorzugt Altarme von Flüssen, Buchten, Lagunen und stehende Gewässer; Fließgewässer mit angrenzenden Wiesen und Ackerflächen bieten der Nutria ebenso Lebensraum.
# • zur Aufzucht der Jungen und als Unterschlupf werden Erdbaue (meterlange Röhrensysteme mit Wohnkessel) im Uferbereich oder in Deichböschungen gegraben   

pop <- rast(
  "data/environmental data/GHS_POP_E2030_GLOBE_R2023A_54009_100_V1_0/GHS_POP_E2030_GLOBE_R2023A_54009_100_V1_0.tif"
)

pop.r <- pop %>%
  crop(vect(st_transform(geo.area, st_crs(pop)))) %>%
  mask(vect(st_transform(geo.area, st_crs(pop))), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]]) #%>%
  #mask(LC.r, inverse = FALSE)
plot(pop.r)
names(pop.r) <- "pop"

expl.var <- c(mc.stack, LC.stack, pop.r)

expl.var.r <- mask(expl.var, 
                   pop.r)
# names(expl.var) <- c("bio2", "bio6", "bio10", "bio15", "bio17", 
#                      "LC", 
#                      "pop")

writeRaster(expl.var.r, 
            "data/sdm data/m.coypusexpl.var.training.tif",
            overwrite = TRUE)

expl.var <- rast("data/sdm data/m.coypusexpl.var.training.tif")
expl.var <-   expl.var %>% 
  crop(vect(geo.area)) %>% # crop for test with reduced area (SA and EUR)
  mask(vect(geo.area), inverse = FALSE)

### check for autocorrelation ====
terra::layerCor(
  expl.var,
  fun = "cor",
  w,
  asSample = TRUE,
  use = "everything",
  maxcell = 5000000
)$correlation

usdm::vif(expl.var)
# Variables        VIF
# 1   T.mean.diurn.range   5.287184
# 2     T.min.cold.month 112.116778
# 3        T.mean.warm.q   6.382548
# 4            prec.seas   2.993135
# 5           prec.dry.q  11.885486
# 6        T.mean.cold.q 121.536700
# 7       LC.crops.share   2.049655
# 8       LC.grass.share   2.188190
# 9  LC.perm.water.share   1.357061
# 10 LC.seas.water.share   1.032652
# 11       LC.tree.share   4.099120
# 12                 pop   1.029352

# too high correlation:
expl.var$T.min.cold.month = NULL
expl.var$prec.dry.q = NULL
expl.var$T.mean.cold.q = NULL

# too low model contribution:
expl.var$LC.crops.share = NULL
expl.var$LC.perm.water.share = NULL
expl.var$LC.seas.water.share = NULL
expl.var$LC.tree.share = NULL
expl.var$pop = NULL




myo.coy <- tibble(myocastor = 1, 
                  x = coords.matrix[, 1], 
                  y = coords.matrix[, 2])

expl.var.training <- expl.var
myo.coy.data <- BIOMOD_FormatingData(
  resp.var = myo.coy$myocastor,
  expl.var = expl.var.training,
  resp.xy = myo.coy[, c("x", "y")],
  resp.name = "myocastor",
  PA.nb.rep = 3,
  PA.nb.absences = 25000,
  PA.strategy = "random",
  filter.raster = TRUE
)

myo.coy.models <- BIOMOD_Modeling(
  bm.format = myo.coy.data,
  models = c("GLM", 
             "GAM", 
             "RF", 
             "GBM"),
  CV.strategy = "random",
  CV.nb.rep = 5,
  CV.perc = .7,
  OPT.strategy = "bigboss",
  var.import = 2,
  metric.eval = c("AUCroc", 
                  "AUCprg", 
                  "TSS"),
  seed.val = 42
)

### model evaluation ====
#### Get evaluation scores & variables importance ====
eval <- get_evaluations(myo.coy.models)
eval %>% dplyr::filter(run %in% c("RUN1", "RUN2", "RUN3", "RUN4", "RUN5") &
                         metric.eval %in% c("ROC")) %>% summary()
eval %>% dplyr::filter(run %in% c("RUN1", "RUN2", "RUN3", "RUN4", "RUN5") &
                         metric.eval %in% c("TSS")) %>% summary()


#### Represent evaluation scores ====
bm_PlotEvalMean(bm.out = myo.coy.models, dataset = 'calibration')
bm_PlotEvalMean(bm.out = myo.coy.models, dataset = 'validation')
bm_PlotEvalBoxplot(bm.out = myo.coy.models, group.by = c('algo', 'run'))

#### Variables importance ====
bm_PlotVarImpBoxplot(bm.out = myo.coy.models,
                     group.by = c('expl.var', 'algo'))

#### Response curves ====
mods <- get_built_models(myo.coy.models, 
                         run = c("RUN1", "RUN2"))
bm_PlotResponseCurves(bm.out = myo.coy.models,
                      models.chosen = mods,
                      fixed.var = 'median')


## build ensemble model ====
myo.coy.em <- myBiomodEM <- BIOMOD_EnsembleModeling(
  bm.mod = myo.coy.models,
  models.chosen = 'all',
  em.by = "all",
  em.algo = "EMwmean",
  metric.eval = c("AUCroc", "AUCprg", "TSS"),
  EMwmean.decay = "proportional",
  var.import = 3,
  do.progress = TRUE)


get_evaluations(myo.coy.em)
get_variables_importance(myo.coy.em)

# Represent evaluation scores
bm_PlotEvalMean(bm.out = myo.coy.em, dataset = 'calibration')
bm_PlotEvalBoxplot(bm.out = myo.coy.em, group.by = c('algo', 'algo'))

gc()

## model projection ====
myo.coy.em.proj <- BIOMOD_Projection(
  bm.mod = myo.coy.models,
  proj.name = "current.present",
  new.env = expl.var.training,
  models.chosen = "all"
)

get_built_models(myo.coy.em)
myo.coy.em.forecast <- BIOMOD_EnsembleForecasting(bm.em = myo.coy.em, 
                                                  #bm.proj = myo.coy.em.proj,
                                                  models.chosen = 'all',
                                                  #models.chosen = "myo.coy_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo",
                                                  metric.binary = 'all',
                                                  metric.filter = 'all',
                                                  new.env = expl.var.training,
                                                  proj.name = "current.ensemble"
)
myo.coy.em.forecast
plot(myo.coy.em.forecast)
x <- rast(myo.coy.em.forecast@proj.out@link[1])
writeRaster(x,
            "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/myocastor coypus/myo.coy.biomod.ensemble.tif")

BIOMOD_Report(myo.coy.em,
              strategy = "report")

em.proj <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/myocastor coypus/myo.coy.biomod.ensemble.tif")

em.roc <- em.proj$myocastor_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo
em.prg <- em.proj$myocastor_EMwmeanByAUCprg_mergedData_mergedRun_mergedAlgo
em.TSS <- em.proj$myocastor_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo

# check if they differ:
summary(em.prg/1000 - em.TSS/1000)
summary(em.roc/1000 - em.TSS/1000)
summary(em.prg/1000 - em.roc/1000)
# overall min = -0.007; overall max = 0.00
# therefore, basically all are the same
