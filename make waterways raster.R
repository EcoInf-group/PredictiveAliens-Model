library(terra)
library(sf)
setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")
LC <- rast(
  "data/environmental data/copernicus landcover classes europe/U2018_CLC2018_V2020_20u1_aggregated_LVL1.tif"
)

eu.waterways <- st_read("C:/Users/JLU-SU/Documents/PredictiveAliens/Traffic/europe osm/all europe/europe-latest.gpkg",
                        "waterways")
head(eu.waterways)
# check which categories are there with 
sort(unique())

empty.r <- LC 
empty.r[!is.na(empty.r)] <- 0 # create empty raster 
plot(empty.r)

st_crs(empty.r) == st_crs(eu.waterways)
eu.waterways <- st_transform(eu.waterways, 
                             st_crs(empty.r))

eu.waterways.r <- empty.r %>% 
  terra::mask(vect(eu.waterways),
              updatevalue = 1,
              inverse = TRUE, 
              touches = TRUE)
