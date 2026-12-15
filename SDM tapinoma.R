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

# define geographic extent ====
# training area:
eur <- c(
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
  "Ireland",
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
  "United Kingdom",
  "Estonia",
  "Lithuania",
  "Bosnia and Herzegovina",
  "Montenegro",
  "Kosovo",
  "North Macedonia",
  "Liechtenstein",
  "Andorra",
  "Morocco",
  "Algeria",
  "Tunisia",
  "Libya",
  "Egypt"
)

gadm.0 <- st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_0") %>%
  st_make_valid()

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
dist.rec.des <- data.table::fread("data/species occurrence data/tapinoma magnum/tapinoma [Destour et al 2024].csv") |>
  dplyr::filter(Species == "T. magnum")
dist.rec.des <- tibble(
  tap.mag = "tapinoma magnum",
  x = dist.rec.des$longitude,
  y = dist.rec.des$latitude,
  year = dist.rec.des$`earliest sample date`)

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
dist.rec.am[370, 2] <- -3.36354

dist.rec <- rbind(comp,
                  dist.rec.des,
                  dist.rec.am
                  ) %>%
  dplyr::filter(year >= 1970) %>%
  na.omit() 
 
dist.rec.bbox <- dist.rec %>%
  st_as_sf(coords = c("x", "y"), crs = 4326) %>%
  st_bbox()
dist.rec.bbox[2] <- 32.75 # extend by 5 degrees to better capture the niche
dist.rec.bbox[3] <- 30 # otherwise too wide and too much absences, there is only one record in azerbaidjan or so, and nothing in between
dist.rec.bbox[4] <- dist.rec.bbox[4] + 5 # extend by 5 degrees to better capture the niche

dist.rec.bbox <- st_as_sfc(dist.rec.bbox)

# make seiferts initial distribution ====
italy <- gadm.0 %>% 
  dplyr::filter(COUNTRY %in% c("Italy", "San Marino"))
med.coast <- st_read("data/species occurrence data/tapinoma magnum/med.coast.gpkg") %>% 
  st_buffer(10000)

italy <- st_union(italy, med.coast)

italy.e <- st_bbox(italy)
italy.e[4] <- 44.5 # set to max latitude 45° (according to Seifert)

erase.mask <-  ext(c(7.41616786737756, 10.5732681792344, 38.3580085806518, 41.7063836951259))

ini.dist.seifert <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") %>%
  crop(vect(italy)) %>%
  mask(vect(italy), inverse = FALSE) %>%
  crop(ext(italy.e)) %>%
  mask(ext(italy.e), inverse = FALSE) %>%
  mask(erase.mask, inverse = TRUE) %>%
  clamp(lower = 0, upper = 400, values = FALSE) %>%
  subst(from = 0:400, 1)
# 

# read and process environmental data: ====
mcl <- list.files("data/environmental data/merraclim 2_5m_mean_00s",
                  full.names = TRUE)
mc.stack <- rast(mcl[c(2, 3, 5, 6)])
names(mc.stack) <- c(#"bio1",
  "bio10", "bio11", "bio13", "bio14")
mc.stack <- mc.stack %>%
  crop(vect(st_transform(dist.rec.bbox, st_crs(mc.stack)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(mc.stack))), inverse = FALSE)
plot(mc.stack)

traffic <- rast(
  "data/traffic data/eu.traffic.volume.raster.german.glm.predict.complete.tiff"
) %>%
  crop(vect(dist.rec.bbox)) %>%
  mask(vect(gadm.0), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]])
plot(traffic)

# presences of other Tapinoma species:
empty.raster <- traffic
empty.raster[!is.na(empty.raster)] <- 0 # create empty raster with no connections or anything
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

other.ants.r <- terra::mask(empty.raster,
                            vect(st_buffer(o.a.xy, 10000)), updatevalue = 1, inverse = TRUE)
other.ants.r <- terra::mask(other.ants.r,
                            vect(st_buffer(t.darioi, 10000)), updatevalue = 1, inverse = TRUE)
other.ants.r <- terra::mask(other.ants.r,
                            vect(st_buffer(t.ibericum, 10000)), updatevalue = 1, inverse = TRUE)
levels(other.ants.r) <- data.frame(id = c(0,1), presence = c("absent", "present"))


elev <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") %>%
  crop(vect(st_transform(dist.rec.bbox, st_crs(traffic)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(traffic))), inverse = FALSE) %>%
  project(traffic) %>%
  resample(traffic)
plot(elev)

LC.l <- list.files("data/environmental data/global landcover classes",
                   full.names = TRUE)

LC.stack <- rast(LC.l[c(2, # Bare-CoverFraction
                        3, # BuiltUp-CoverFraction
                        4, # Crops-CoverFraction
                        6, # Grass-CoverFraction (was somehow important when using the categorical data...)
                        10 # Tree-CoverFraction
                        )]) %>% 
  crop(vect(st_transform(dist.rec.bbox, st_crs(traffic)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(traffic))), inverse = FALSE) %>%
  project(traffic) %>%
  resample(traffic)

# # note: population probably heavily biased because reflects sampling effort/ probability of detection
pop <- rast(
  "data/environmental data/GHS_POP_E2030_GLOBE_R2023A_54009_100_V1_0/GHS_POP_E2030_GLOBE_R2023A_54009_100_V1_0.tif"
)

pop.training <- pop %>%
  crop(vect(st_transform(dist.rec.bbox, st_crs(pop)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(pop))), inverse = FALSE) %>%
  project(traffic) %>%
  resample(traffic)
plot(pop.training)

elev.mask <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") %>%
  crop(vect(st_transform(dist.rec.bbox, st_crs(traffic)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(traffic))), inverse = FALSE) %>%
  project(traffic) %>%
  resample(traffic) %>%
  clamp(lower = -Inf, upper = 600, values = FALSE) # The altitudinal distribution of 122 nest sites is 134 ± 211 [-15, 1509] m with 97% of the findings made below 600 m. One outlier at 1509m altitude (Seifert et al 2024)
plot(elev.mask)

expl.var.training <- c(
  mc.stack,
  LC.stack,
  pop.training,
  elev,
  other.ants.r,
  traffic) %>% 
  terra::mask(elev.mask,
              updatevalue = NA,
              inverse = FALSE) %>%
  crop(vect(st_transform(dist.rec.bbox, st_crs(traffic)))) %>%
  mask(vect(st_transform(gadm.0, st_crs(traffic))), inverse = FALSE)

names(expl.var.training) <- c("T.mean.warm.q",
                              "T.mean.cold.q",
                              "prec.wet.m",
                              "prec.dry.m",
                               "LC.bare.share",
                              "LC.built.up.share",
                              "LC.crops.share",
                              "LC.grass.share",
                              "LC.tree.share",
                              "pop",
                               "elev",
                               "ant.pres",
                              "traffic"
                              )

# writeRaster(expl.var.training,
#             "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/sdm data/t.magnum/expl.var.training.max.elev.600m.tif",
#             overwrite = TRUE)

## read env.data ====
expl.var.training <- 
  rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/sdm data/t.magnum/expl.var.training.max.elev.600m.tif")

## check for autocorrelation --------------------------------------------------
terra::layerCor(
  expl.var.training,
  fun = "cor",
  w,
  asSample = TRUE,
  use = "complete.obs",
  maxcell = 10000000
)$correlation

# T.mean.warm.q T.mean.cold.q   prec.wet.m  prec.dry.m LC.bare.share LC.built.up.share LC.crops.share LC.grass.share LC.tree.share         pop         elev     ant.pres      traffic
# T.mean.warm.q        1.00000000   0.742867454  0.328730984  0.59024315   0.465196166        0.08160939     0.17414682   -0.077947321   -0.43958770  0.06074264  0.028038511  0.055185592 -0.017740800
# T.mean.cold.q        0.74286745   1.000000000  0.147125382  0.94196674   0.335904172        0.18432784     0.19887699    0.264149626   -0.57288099  0.12036159 -0.003074991  0.075994125  0.039608683
# prec.wet.m           0.32873098   0.147125382  1.000000000  0.12042968  -0.143145457        0.09774202     0.16701770   -0.226525782   -0.04228178  0.06375380 -0.261360428  0.004116289 -0.009161195
# prec.dry.m           0.59024315   0.941966738  0.120429681  1.00000000   0.147765252        0.17361556     0.14427943    0.374844096   -0.48616630  0.11812898  0.028863152  0.076499062  0.033899141
# LC.bare.share        0.46519617   0.335904172 -0.143145457  0.14776525   1.000000000       -0.08050437    -0.19526778   -0.146635967   -0.24549823 -0.02827707  0.002895408 -0.001680965 -0.029455363
# LC.built.up.share    0.08160939   0.184327840  0.097742024  0.17361556  -0.080504367        1.00000000     0.06972329   -0.141220470   -0.27436153  0.71938340 -0.128664205  0.109494817  0.259992374
# LC.crops.share       0.17414682   0.198876989  0.167017696  0.14427943  -0.195267785        0.06972329     1.00000000   -0.142976973   -0.67400097 -0.04671035 -0.210839845 -0.028682206  0.048839467
# LC.grass.share      -0.07794732   0.264149626 -0.226525782  0.37484410  -0.146635967       -0.14122047    -0.14297697    1.000000000   -0.21349497 -0.08731374  0.187235184  0.008318584 -0.056631670
# LC.tree.share       -0.43958770  -0.572880992 -0.042281777 -0.48616630  -0.245498230       -0.27436153    -0.67400097   -0.213494969    1.00000000 -0.14021745  0.152009139 -0.035167267 -0.071222876
# pop                  0.06074264   0.120361592  0.063753800  0.11812898  -0.028277071        0.71938340    -0.04671035   -0.087313735   -0.14021745  1.00000000 -0.070433995  0.083211995  0.182343727
# elev                 0.02803851  -0.003074991 -0.261360428  0.02886315   0.002895408       -0.12866421    -0.21083984    0.187235184    0.15200914 -0.07043400  1.000000000 -0.018208898 -0.053008834
# ant.pres             0.05518559   0.075994125  0.004116289  0.07649906  -0.001680965        0.10949482    -0.02868221    0.008318584   -0.03516727  0.08321200 -0.018208898  1.000000000  0.051648381
# traffic             -0.01774080   0.039608683 -0.009161195  0.03389914  -0.029455363        0.25999237     0.04883947   -0.056631670   -0.07122288  0.18234373 -0.053008834  0.051648381  1.000000000

expl.var.training$T.mean.cold.q <- NULL
expl.var.training$pop <- NULL

usdm::vif(expl.var.training[[-10]]) # without ant.pres, because categorical
# 1      T.mean.warm.q 2.967802
# 2         prec.wet.m 1.525539
# 3         prec.dry.m 2.377910
# 4      LC.bare.share 3.264850
# 5  LC.built.up.share 1.683214
# 6     LC.crops.share 4.914848
# 7     LC.grass.share 2.712207
# 8      LC.tree.share 6.254179
# 9               elev 1.248654
# 10           traffic 1.050504

# add distr records from Seiferts knowledge ====
ini.dist.seifert <- ini.dist.seifert %>%
  project(expl.var.training$traffic) %>%
  resample(expl.var.training$traffic)

ini.cells <- xyFromCell(ini.dist.seifert, 
                        cells(ini.dist.seifert, 1)[[1]])

set.seed(123)
dist.rec.random <- ini.cells[sample(1:nrow(ini.cells), 200),]

dist.rec.random <- tibble(tap.mag = 1,
                          x = dist.rec.random[,1],
                          y = dist.rec.random[,2],
                          year = 1950)

# model building --------------------------------------------------------------
gc()

dist.rec$tap.mag <- 1
dist.rec <- rbind(dist.rec,
                  dist.rec.random)

# out because not relevant:
expl.var.training$ant.pres <- NULL
expl.var.training$elev <- NULL
expl.var.training$LC.crops.share <- NULL
expl.var.training$LC.grass.share <- NULL
expl.var.training$LC.tree.share <- NULL
expl.var.training$prec.wet.m <- NULL
expl.var.training$traffic <- NULL
expl.var.training$LC.bare.share <- NULL

tap.mag.data <- BIOMOD_FormatingData(
  resp.var = dist.rec$tap.mag,
  expl.var = expl.var.training,
  resp.xy = dist.rec[, c("x", "y")],
  resp.name = "tap.mag",
  PA.nb.rep = 3, # usually 5, 1 for testing
  PA.nb.absences = 1000, # usually 500, testing here
  PA.strategy = "disk",
  #PA.strategy = "random",
  filter.raster = TRUE,
  PA.dist.min = 10000#, # used for PA.strategy = "disk"
  #PA.dist.max = 250000 # used for PA.strategy = "disk"
)


tap.mag.models <- BIOMOD_Modeling(
  bm.format = tap.mag.data,
  modeling.id = "tap.mag",
  models = c("GBM",
             "RF",
             "GLM",
             "GAM"),
  CV.strategy = "random",
  CV.nb.rep = 5,
  CV.perc = .7,
  OPT.strategy = "bigboss",
  var.import = 2,
  metric.eval = c("AUCroc", "AUCprg", "TSS"),
  seed.val = 42
)

tap.mag.models

# Get evaluation scores & variables importance
eval <- get_evaluations(tap.mag.models)

get_variables_importance(tap.mag.models)

# Represent evaluation scores
bm_PlotEvalMean(bm.out = tap.mag.models, dataset = 'calibration')
bm_PlotEvalMean(bm.out = tap.mag.models, dataset = 'validation')
bm_PlotEvalBoxplot(bm.out = tap.mag.models, group.by = c('algo', 'run'))

# Represent variables importance
bm_PlotVarImpBoxplot(bm.out = tap.mag.models,
                     group.by = c('expl.var', 'algo'))

# Response curves:
mods <- get_built_models(tap.mag.models, algo = "GBM")
bm_PlotResponseCurves(bm.out = tap.mag.models,
                      models.chosen = mods,
                      fixed.var = 'median')

bm_PlotResponseCurves(bm.out = tap.mag.models,
                      models.chosen = mods,
                      fixed.var = 'min')



gc()

tap.mag.em <- myBiomodEM <- BIOMOD_EnsembleModeling(
  bm.mod = tap.mag.models,
  models.chosen = 'all',
  em.by = "all",
  em.algo = "EMwmean",
  #metric.select = c("AUCroc", "AUCprg", "TSS"),
  metric.eval = c("AUCroc", "AUCprg", "TSS"),
  EMwmean.decay = "proportional",
  #nb.cpu = 10,
  var.import = 3,
  do.progress = TRUE)


tap.mag.em

get_evaluations(tap.mag.em)
get_variables_importance(tap.mag.em)

# Represent evaluation scores
bm_PlotEvalMean(bm.out = tap.mag.em, dataset = 'calibration')
bm_PlotEvalBoxplot(bm.out = tap.mag.em, group.by = c('algo', 'algo'))

gc()

get_built_models(tap.mag.em)
tap.mag.em.forecast <- BIOMOD_EnsembleForecasting(bm.em = tap.mag.em, 
                                                  #bm.proj = tap.mag.em.proj,
                                                  models.chosen = 'all',
                                                  #models.chosen = "tap.mag_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo",
                                                  metric.binary = 'all',
                                                  metric.filter = 'all',
                                                  new.env = expl.var.training,
                                                  proj.name = "current.ensemble"
)

tap.mag.em.forecast
plot(tap.mag.em.forecast)

writeRaster(rast(tap.mag.em.forecast@proj.out@link[1]),
            "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/tapinoma magnum/tap.mag.biomod.ensemble.tif",
            overwrite = TRUE)

BIOMOD_Report(tap.mag.em,
              strategy = "report")

em.proj <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/tapinoma magnum/tap.mag.biomod.ensemble.tif")

em.roc <- em.proj$tap.mag_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo
em.prg <- em.proj$tap.mag_EMwmeanByAUCprg_mergedData_mergedRun_mergedAlgo
em.TSS <- em.proj$tap.mag_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo

# check if they differ:
summary(em.prg/1000 - em.TSS/1000)
summary(em.roc/1000 - em.TSS/1000)
summary(em.prg/1000 - em.roc/1000)
# overall min = -0.007; overall max = 0.006
# therefore, basically all are the same