make.res.raster <-  function(input.r, 
                             aggregation = 1, # 10 für tapinoma
                             suitability.threshold = 0.5,
                             conversion = 1,
                             min.res = 1,
                             max.res = 1000
                             ) {
  #internal.r <- 1 / max(values(input.r), na.rm = TRUE) * input.r # with this step it is set to a scale of 0 to 1
  #internal.r <- input.r # from biomods scale of 0 to 1000 to 0 to 100
  internal.r <- input.r

  internal.r <- ((internal.r - minmax(internal.r)[1]) / (minmax(internal.r)[2] - minmax(internal.r)[1])) * (max.res - min.res) + min.res
  
  internal.r <- aggregate(internal.r, 
                     aggregation, # making the raster more coarse to avoid overly high resolution and reduce computing time; INCLUDE IN ASGRID() BELOW!!
                     fun = mean, 
                     na.rm = TRUE)
  
  NAs <- which.lyr(is.na(internal.r[[1]])) %>% # 
    cells()
  
  mask.thresh <- suitability.threshold
  
  mask <- which.lyr(internal.r[[1]] <= mask.thresh) %>% # gets a spatraster that has only cells where the suitability is equal or below the mask.thresh, this will be used as unsuitability mask in the dispersal function
    cells() # gets the cell numbers of these cells; these are then set to 0 (i.e. unoccupied in the result.r in the dispersal() function)
  
  internal.r[internal.r < mask.thresh] <- 0
  
  for(i.conv in 1:length(conversion)){
    # i.conv = 1
    conv.r <- internal.r ^ conversion[i.conv] # exponential conversion from habitat suitability to resistance instead of linear.
    #conv.r <- 1 / max(values(conv.r), na.rm = TRUE) * conv.r # with this step it is set to a scale of 0 to 1 (again) irrespective of the transformation
    conv.r <- ((conv.r - minmax(conv.r)[1]) / (minmax(conv.r)[2] - minmax(conv.r)[1])) * (max.res - min.res) + min.res
    
    conv.r.inv <- conv.r * -1 + max(values(conv.r[[1]]), na.rm = TRUE) # transform (i.e. invert) suitability raster to resistance raster.

    # IN RAWSPREAD ALL CELLS HAVE TO BE >= 1 !!!
    conv.r.inv <- conv.r.inv + 1 
    #
    
    conv.r.inv[NAs] <- 10000
    
    conv.r.inv <- asgrid(
      conv.r.inv,
      # convert raster to grid format for spread function
      xll = xmin(conv.r.inv),
      yll = ymin(conv.r.inv),
      cellsize = aggregation * 1000
    ) # update cellsize with the aggregate factor * 1000m

    
    if(i.conv == 1){
      output.list <- c(paste0("power.", conversion[i.conv]))
      m.stack <- list(conv.r.inv$m)
    } else{
      output.list <- c(output.list, 
                       paste0("power.", conversion[i.conv]))
      m.stack[[i.conv]] <- conv.r.inv$m
    }
  }
  
  return(
    list(
      mask = mask,
      m.names = output.list,
      m = m.stack
      )
    )
}


#
#
#
#
#