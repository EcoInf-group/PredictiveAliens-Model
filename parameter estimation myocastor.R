### define input which is not varied -------------------------------------------

#
#

#
#
#
### define input ---------------------------------------------------------------
# from "spread simulation myocastor"


## parameter estimation --------------------------------------------------------
### net.spread = FALSE ====
parameters <- tidyr::crossing(
  net.spread = c(FALSE),  # TRUE insanely increases computing time, do it separately with reduced combinations of parameters.
  spread.val = c(1000, 1500, 2000),
  thresh.disp.factor = c(.1,.5,.9),
  transformation = c("power.1", "power.1.5", "power.2"), 
  min.tr.quantile = c(.99), # vary only when net.spread = TRUE!
  max.dist.quantile = c(.99), # vary only when net.spread = TRUE!
  time.steps = c(15)
)

start.time <- Sys.time()
for(i.p in 10:nrow(parameters)){
  print(paste("i.p:", i.p))
  spread.val <- parameters[i.p,]$spread.val
  thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
  time.steps <- parameters[i.p,]$time.steps
  min.tr <- quantile(traffic, 
                     probs = c(parameters[i.p,]$min.tr.quantile), na.rm = TRUE)[[1]]
  max.dist <- quantile(distances, 
                       probs = c(parameters[i.p,]$max.dist.quantile), na.rm = TRUE)[[1]]
  gbm.r.inv <- get(parameters[i.p,]$transformation)
      
      
  out <- par.dispersal(
    land.spread = TRUE,
    net.spread = parameters[i.p,]$net.spread,
    
    spread.val = spread.val,
    thresh.disp.factor = thresh.disp.factor,
    time.steps = parameters[i.p, ]$time.steps,
    dist.ini = myo.coy.xy.ini,
    ini.nodes = ini.nodes,
    gbm.r.inv = gbm.r.inv,
    name.gbm.r.inv = parameters[i.p,]$transformation,
    ref.raster = ref.raster,
    result.r = ref.raster,
    ref.dist.r = ref.dist.r,
    plot.result = TRUE,
    sample.nodes.from.raster = TRUE,
    unsuitability.mask = mask,
    min.tr = min.tr,
    max.dist = max.dist,
    cores = 10
  )
  
  if(i.p == 1){
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
        
    optim.output <- out$accuracies
    
    write.csv(optim.output, 
              "data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.no.waterways.continued.csv",
              row.names = FALSE)
    
  } else {
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
        
    optim.output <- bind_rows(optim.output, out$accuracies)
        
    if(i.p %in% c(seq(1, nrow(parameters), 1), nrow(parameters))) {
      write.csv(optim.output, 
                "data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.no.waterways.continued.csv",
                row.names = FALSE)
    }

    print(Sys.time() - start.time)
  }
}

finish <- Sys.time()
finish - start.time


### net.spread = TRUE with waterways in resistance map ====
parameters <- tidyr::crossing(
  net.spread = c(TRUE),  # TRUE insanely increases computing time, do it separately with reduced combinations of parameters.
  spread.val = c(1000, 1500, 2000),
  thresh.disp.factor = c(.1,.5,.9),
  transformation = c("power.1", "power.1.5", "power.2"), 
  min.tr.quantile = c(.05, .5, .95), # vary only when net.spread = TRUE!
  max.dist.quantile = c(.05, .5,.95), # vary only when net.spread = TRUE!
  time.steps = c(15)
)

# don't know why, but has to share...:
power.1 = mori::share(power.1)
power.1.5 = mori::share(power.1.5)
power.2 = mori::share(power.2)

start.time <- Sys.time()
for(i.p in 84:nrow(parameters)){ # continue with 84 (date: 14.12.2026)
  print(paste("i.p:", i.p))
  spread.val <- parameters[i.p,]$spread.val
  thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
  time.steps <- parameters[i.p,]$time.steps
  min.tr <- quantile(traffic, 
                     probs = c(parameters[i.p,]$min.tr.quantile), na.rm = TRUE)[[1]]
  max.dist <- quantile(distances, 
                       probs = c(parameters[i.p,]$max.dist.quantile), na.rm = TRUE)[[1]]
  gbm.r.inv <- get(parameters[i.p,]$transformation)
  
  
  out <- par.dispersal(
    land.spread = TRUE,
    net.spread = parameters[i.p,]$net.spread,
    
    spread.val = spread.val,
    thresh.disp.factor = thresh.disp.factor,
    time.steps = parameters[i.p, ]$time.steps,
    dist.ini = myo.coy.xy.ini,
    ini.nodes = ini.nodes,
    gbm.r.inv = gbm.r.inv,
    name.gbm.r.inv = parameters[i.p,]$transformation,
    ref.raster = ref.raster,
    result.r = ref.raster,
    ref.dist.r = ref.dist.r,
    plot.result = TRUE,
    sample.nodes.from.raster = TRUE,
    unsuitability.mask = mask,
    min.tr = min.tr,
    max.dist = max.dist,
    cores = 10
  )
  
  if(i.p == 1){
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- out$accuracies
    write.csv(optim.output, 
              "data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.TRUE.and.water.cont.csv",
              row.names = FALSE)
    
  } else {
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- bind_rows(optim.output, out$accuracies)
    
    if(i.p %in% c(seq(1, nrow(parameters), 1), nrow(parameters))) {
      write.csv(optim.output, 
                "data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.TRUE.and.water.cont.csv",
                row.names = FALSE)
    }
    
    print(Sys.time() - start.time)
  }
}

finish <- Sys.time()
finish - start.time




### net.spread = TRUE WITHOUT waterways in resistance map ====
parameters <- tidyr::crossing(
  net.spread = c(TRUE),  # TRUE insanely increases computing time, do it separately with reduced combinations of parameters.
  spread.val = c(1000, 1500, 2000),
  thresh.disp.factor = c(.1,.5,.9),
  transformation = c("power.1", "power.1.5", "power.2"), 
  min.tr.quantile = c(.05, .5, .95), # vary only when net.spread = TRUE!
  max.dist.quantile = c(.05, .5,.95), # vary only when net.spread = TRUE!
  time.steps = c(15)
)

# don't know why, but has to share...:
power.1 = mori::share(power.1)
power.1.5 = mori::share(power.1.5)
power.2 = mori::share(power.2)

start.time <- Sys.time()
for(i.p in 12:nrow(parameters)){ # continue with 84 (date: 14.12.2026)
  print(paste("i.p:", i.p))
  spread.val <- parameters[i.p,]$spread.val
  thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
  time.steps <- parameters[i.p,]$time.steps
  min.tr <- quantile(traffic, 
                     probs = c(parameters[i.p,]$min.tr.quantile), na.rm = TRUE)[[1]]
  max.dist <- quantile(distances, 
                       probs = c(parameters[i.p,]$max.dist.quantile), na.rm = TRUE)[[1]]
  gbm.r.inv <- get(parameters[i.p,]$transformation)
  
  
  out <- par.dispersal(
    land.spread = TRUE,
    net.spread = parameters[i.p,]$net.spread,
    
    spread.val = spread.val,
    thresh.disp.factor = thresh.disp.factor,
    time.steps = parameters[i.p, ]$time.steps,
    dist.ini = myo.coy.xy.ini,
    ini.nodes = ini.nodes,
    gbm.r.inv = gbm.r.inv,
    name.gbm.r.inv = parameters[i.p,]$transformation,
    ref.raster = ref.raster,
    result.r = ref.raster,
    ref.dist.r = ref.dist.r,
    plot.result = TRUE,
    sample.nodes.from.raster = TRUE,
    unsuitability.mask = mask,
    min.tr = min.tr,
    max.dist = max.dist,
    cores = 14
  )
  
  if(i.p == 1){
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- out$accuracies
    write.csv(optim.output, 
              "data/simulation output/myocastor coypus/14.12.2026.parameter estimation.net.spread.TRUE.without.water.cont.3.csv",
              row.names = FALSE)
    
  } else {
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- bind_rows(optim.output, out$accuracies)
    
    if(i.p %in% c(seq(1, nrow(parameters), 1), nrow(parameters))) {
      write.csv(optim.output, 
                "data/simulation output/myocastor coypus/14.12.2026.parameter estimation.net.spread.TRUE.without.water.cont.3.csv",
                row.names = FALSE)
    }
    
    print(Sys.time() - start.time)
  }
}

finish <- Sys.time()
finish - start.time
