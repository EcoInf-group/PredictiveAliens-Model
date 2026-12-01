# consider Eichenberg et al (2021) https://onlinelibrary.wiley.com/doi/abs/10.1111/gcb.15447 for environmental variables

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

# define geographic extent ====
# training area:
geo.area <- st_read("data/environmental data/gadm.0.europe.SA.gpkg")

# for projection:
ger <- st_read("data/environmental data/world_gadm_410-levels.gpkg", layer = "ADM_0") %>%
  dplyr::filter(COUNTRY == "Germany")

# europe:
# eur.gadm.0 <- st_read("data/environmental data/gadm.0.europe.gpkg")

# read and process distr. data ====
sen.ina <- read.csv("data/species occurrence data/senecio inaequidens/gbif.22.01.2026.csv", 
                    sep = "\t")
sen.ina <- sen.ina %>% 
  dplyr::filter(year >= 1970) %>%
  dplyr::filter(basisOfRecord %in% c("HUMAN_OBSERVATION", 
                                     "LIVING_SPECIMEN", 
                                     "OBSERVATION")) %>%
  dplyr::filter(coordinateUncertaintyInMeters <= 10000)

add <- read.csv("data/species occurrence data/senecio inaequidens/SenecioSpread_HegerBoehmerCaspianSuppl.csv",
                sep = ";")

sen.ina <- tibble(
  senecio = 1,
  x = c(sen.ina$decimalLongitude, add$Long),
  y = c(sen.ina$decimalLatitude, add$Lat)
) %>%
  na.omit()

sen.ina.XY <- sen.ina[, c("x", "y")]

# read and process environmental data ====
mc.l <- list.files("data/environmental data/merraclim 2_5m_mean_00s",
                  full.names = TRUE)
mc.stack <- rast(mc.l[c(1,2,3,4,7,8,9)]) %>% #bio1, 10,11, 12,15, 16,17
  crop(vect(geo.area)) %>%
  mask(vect(geo.area), inverse = FALSE)

nitr <- geodata::soil_world(var = "nitrogen",
                            depth = 5,
                            stat = "mean",
                            path = "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/environmental data/soil nitrogen") %>%
  crop(vect(geo.area)) %>%
  mask(vect(geo.area), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]])


LC.l <- list.files("data/environmental data/global landcover classes",
                   full.names = TRUE)

LC.stack <- rast(LC.l[c(3)]) %>% # built.up cover fraction
  crop(vect(geo.area)) %>%
  mask(vect(geo.area), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]])

elev <- terra::rast("data/environmental data/wc2.1_30s_elev/wc2.1_30s_elev.tif") 

elev <- elev %>% 
  crop(vect(st_transform(geo.area, st_crs(elev)))) %>%
  mask(vect(st_transform(geo.area, st_crs(elev))), inverse = FALSE) %>%
  project(mc.stack[[1]]) %>%
  resample(mc.stack[[1]])
plot(elev)

expl.var <- c(mc.stack,
              elev,
              nitr,
              LC.stack)

names(expl.var) <- c("T.ann.mean", "T.warm.q", "T.cold.q", "prec.ann", "prec.seas", "prec.wet.q", "prec.dry.q",
                     "elevation",
                     "soil.N",
                     "built.up.cover.fraction")

writeRaster(expl.var,
            "data/sdm data/s.inaequidens/expl.var.training.eur.SA.tif",
            overwrite = TRUE)

expl.var <- rast("data/sdm data/s.inaequidens/expl.var.training.eur.SA.tif")

## env. autocorrelation ====
terra::layerCor(
  expl.var,
  fun = "cor",
  w,
  asSample = TRUE,
  use = "everything",
  maxcell = 5000000
)$correlation

# out because too highly correlated with others:
expl.var$T.ann.mean <- NULL
expl.var$prec.ann <- NULL
expl.var$prec.dry.q <- NULL # An Trockenstandorten häufiger als an frischen, feuchte Stellen werden gemieden. -> Feuchte als limitierende Variable. https://www.oekologie-seite.de/index.php?id=24&pid=2330
expl.var$T.warm.q <- NULL # Kolline Art, warmtemperat bis submediterran. Verbreitungsschwerpunkt im südlichen Mitteleuropa. -> Kälte aös limitierende Variable. https://www.oekologie-seite.de/index.php?id=24&pid=2330


usdm::vif(expl.var)
# Variables      VIF
# 1                T.cold.q 4.340705
# 2               prec.seas 3.642079
# 3              prec.wet.q 5.996164
# 4               elevation 1.810481
# 5                  soil.N 2.701848
# 6 built.up.cover.fraction 1.163469

# out because too little variable contribution in single models (tested in the models below and re-run from here w/o this variable before ensemble modelling):
expl.var$elevation <- NULL

# reduce distr. data duplicates ====
sen.ina.red <- one.rec.per.grid.cell(
  ref.raster = expl.var[[1]],
  occurences = cbind(
    lon = sen.ina$x,
    lat = sen.ina$y)) %>%
  na.omit()

sen.ina <- tibble(senecio = 1,
                  x = sen.ina.red[,1],
                  y = sen.ina.red[,2])

# model building ====
## get model data ====
sen.ina.data <- BIOMOD_FormatingData(
  resp.var = sen.ina$senecio,
  expl.var = expl.var,
  resp.xy = sen.ina[, c("x", "y")],
  resp.name = "senecio",
  PA.nb.rep = 3,
  PA.nb.absences = 18000, # instead of nrow(sen.ina)
  PA.strategy = "random",
  filter.raster = TRUE#,
  #dir.name = "data/biomod working directory/senecio inaequidens/"
)

## build single models ====
sen.ina.models <- BIOMOD_Modeling(
  bm.format = sen.ina.data,
  models = c("GBM", "RF", "GLM"),
  CV.strategy = "random",
  CV.nb.rep = 5,
  CV.perc = .7,
  OPT.strategy = "bigboss",
  var.import = 2,
  metric.eval = c("AUCroc", "AUCprg", "TSS"),
  seed.val = 42
)

### model evaluation ====
#### Get evaluation scores & variables importance ====
eval <- get_evaluations(sen.ina.models)
eval %>% dplyr::filter(run %in% c("RUN1", "RUN2", "RUN3", "RUN4", "RUN5") &
                         metric.eval %in% c("ROC")) %>% 
  summary()
eval %>% dplyr::filter(run %in% c("RUN1", "RUN2", "RUN3", "RUN4", "RUN5") &
                         metric.eval %in% c("TSS")) %>% 
  summary()


#### Represent evaluation scores ====
bm_PlotEvalMean(bm.out = sen.ina.models, dataset = 'calibration')
bm_PlotEvalMean(bm.out = sen.ina.models, dataset = 'validation')
bm_PlotEvalBoxplot(bm.out = sen.ina.models, group.by = c('algo', 'run'))

#### Variables importance ====
bm_PlotVarImpBoxplot(bm.out = sen.ina.models,
                     group.by = c('expl.var', 'algo'))

#### Response curves ====
mods <- get_built_models(sen.ina.models, 
                         run = c("RUN1", "RUN2", "RUN3", "RUN4", "RUN5"))
bm_PlotResponseCurves(bm.out = sen.ina.models,
                      models.chosen = mods,
                      fixed.var = 'median')

gc()
## build ensemble model ====
sen.ina.em <- myBiomodEM <- BIOMOD_EnsembleModeling(
  bm.mod = sen.ina.models,
  models.chosen = 'all',
  em.by = "all",
  em.algo = "EMwmean",
  metric.eval = c("AUCroc", "AUCprg", "TSS"),
  EMwmean.decay = "proportional",
  var.import = 3,
  do.progress = TRUE)

sen.ina.em

get_evaluations(sen.ina.em)
get_variables_importance(sen.ina.em)

# Represent evaluation scores
bm_PlotEvalMean(bm.out = sen.ina.em, dataset = 'calibration')
bm_PlotEvalBoxplot(bm.out = sen.ina.em, group.by = c('algo', 'algo'))

gc()

## model projection ====
expl.var.proj <- expl.var %>%
  crop(vect(ger)) %>%
  mask(vect(ger), 
       inverse = FALSE)

sen.ina.em.proj <- BIOMOD_Projection(
  bm.mod = sen.ina.models,
  proj.name = "current.present",
  new.env = expl.var.proj,
  models.chosen = "all"
)

get_built_models(sen.ina.em)
sen.ina.em.forecast <- BIOMOD_EnsembleForecasting(bm.em = sen.ina.em, 
                                                  #bm.proj = sen.ina.em.proj,
                                                  models.chosen = 'all',
                                                  #models.chosen = "sen.ina_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo",
                                                  metric.binary = 'all',
                                                  metric.filter = 'all',
                                                  new.env = expl.var.proj,
                                                  proj.name = "current.ensemble"
)
sen.ina.em.forecast
plot(sen.ina.em.forecast)
x <- rast(sen.ina.em.forecast@proj.out@link[1])
writeRaster(x,
            "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/senecio inaequidens/sen.ina.biomod.ensemble.tif")

BIOMOD_Report(sen.ina.em,
              strategy = "report")

em.proj <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/senecio inaequidens/sen.ina.biomod.ensemble.tif")
proj.name = "current.ensemble"
bm.em <- sen.ina.em
nameProj <- paste0("proj_", proj.name)
namePath <- file.path(bm.em@dir.name, bm.em@sp.name, nameProj)
sen.ina.em@dir.name
filename <- file.path(namePath
                      , paste0(em.name, ifelse(output.format == ".RData", ".tif", output.format)))


em.proj <- rast("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/senecio inaequidens/sen.ina.biomod.ensemble.tif")

em.roc <- em.proj$senecio_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo
em.prg <- em.proj$senecio_EMwmeanByAUCprg_mergedData_mergedRun_mergedAlgo
em.TSS <- em.proj$senecio_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo

# check if they differ:
summary(em.prg/1000 - em.TSS/1000)
summary(em.roc/1000 - em.TSS/1000)
summary(em.prg/1000 - em.roc/1000)
# overall min = -0.006; overall max = 0.008
# therefore, basically all are the same

x11()
par(mfrow= c(1,2))
plot(em.roc)
plot(focal(em.roc,
           w = 5,
           fun = "mean",
           na.policy = "only"))

em.proj.interpolated <- focal(
  em.proj,
  w = 5, # define the size of the interpolation window, default = 3, but that fails to interpolate e.g. Berlin.
  fun = "mean",
  na.policy = "only") %>% # only for NA cells.
  crop(vect(ger)) %>% # also interpolates edge cells, therefore has to be masked again.
  mask(vect(ger), 
       inverse = FALSE)


writeRaster(em.proj.interpolated,
            "C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation input data/senecio inaequidens/sen.ina.biomod.ensemble.interpolated.tif")
