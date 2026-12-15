### define input which is not varied -------------------------------------------


## parameter estimation --------------------------------------------------------
### net.spread = TRUE ====
parameters <- tidyr::crossing(
  net.spread = c(TRUE), # with TRUE on other core
  spread.val = c(1000, 1500, 2000), # , 1.5, 2
  thresh.disp.factor = c(.1,.5,.9), #0.5, 0.75, 1
  transformation = c("power.1", "power.1.5", "power.2"),
  min.tr.quantile = c(.05,.5,.95),
  max.dist.quantile = c(.05,.5,.95),
  time.steps = c(40)
)
gc()


start.time <- Sys.time()
for(i.p in 1:nrow(parameters)){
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
    time.steps = time.steps,
    dist.ini = sen.ini,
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
    
    cores = 3
  )
  
  if(i.p == 1){
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- out$accuracies
    
  } else {
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- bind_rows(optim.output, out$accuracies)
    
  }
  if(i.p %in% c(seq(1,nrow(parameters), 1), nrow(parameters))) {
    write.csv(optim.output, 
              "data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.TRUE.no.traffic.in.res.raster.csv",
              row.names = FALSE)
  }
}

finish <- Sys.time()
finish - start.time

### net.spread = FALSE ====
parameters <- tidyr::crossing(
  net.spread = c(FALSE), # with TRUE on other core
  spread.val = c(1000, 1500, 2000), # , 1.5, 2
  thresh.disp.factor = c(.1,.5,.9), #0.5, 0.75, 1
  transformation = c("power.1", "power.1.5", "power.2"),
  min.tr.quantile = c(.99),
  max.dist.quantile = c(.99),
  time.steps = c(40)
)
gc()


start.time <- Sys.time()
for(i.p in 241:nrow(parameters)){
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
    time.steps = time.steps,
    dist.ini = sen.ini,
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
    
    cores = 3
  )
  
  if(i.p == 1){
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- out$accuracies
    
  } else {
    out$accuracies$min.tr.quantile <- parameters[i.p,]$min.tr.quantile
    out$accuracies$transformation <- parameters[i.p,]$transformation
    out$accuracies$thresh.disp.factor <- parameters[i.p,]$thresh.disp.factor
    out$accuracies$max.dist.quantile <- parameters[i.p,]$max.dist.quantile
    
    optim.output <- bind_rows(optim.output, out$accuracies)
    
  }
  if(i.p %in% c(seq(1,nrow(parameters), 10), nrow(parameters))) {
    write.csv(optim.output, 
              "data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.FALSE.no.traffic.csv",
              row.names = FALSE)
  }
}

finish <- Sys.time()
finish - start.time

