source("code/PredictiveAliens-Model_git/[function] parallel dispersal function v2.R") 
traffic.m.exp <- readRDS("data/traffic data/all.traffic.matrix.exp.RDS")

time.steps = 60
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
  
  unsuitability.mask = mask, 
  traffic.m = traffic.m.exp, 
  propagule.pressure.threshold = 500,
  decay = .5,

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
plot(dplyr::filter(nodes, ID %in% c(out[[2]])), add = TRUE, col = "red")
plot(ref.dist.r[[3]],
     main = "final reference distribution",
     background = "darkgrey")

plot(out[[4]][[26]])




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
plot(mask(empty.sdm, clamp(out[[4]][[30]],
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

