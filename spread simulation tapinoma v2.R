source("code/PredictiveAliens-Model_git/[function] parallel dispersal function v2.R") 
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

## run function ----------------------------------------------------------------
out <- par.dispersal.v2(
  land.spread = TRUE,
  net.spread = FALSE,
  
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
