# read and prepare data ====
library(dplyr)
setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")
net <- read.csv("data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.TRUE.csv")
net.c <- read.csv("data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.TRUE.cont.csv")
net.data <- rbind(net, 
             net.c)
net.data$traffic <- "no"

net.no.traffic <- read.csv("data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.TRUE.no.traffic.in.res.raster.csv")
net.no.traffic$traffic <- "yes"

net.data <- rbind(net.data, net.no.traffic)
no.network.data <- read.csv("data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.FALSE.csv")
no.network.data$traffic <- "yes"
no.net.no.traffic.data <- read.csv("data/simulation output/senecio inaequidens/temporal.parameter.estimation.net.spread.FALSE.no.traffic.csv")
no.net.no.traffic.data$traffic <- "no"

no.network.data <- rbind(no.network.data,
                no.net.no.traffic.data)


all.data <- rbind(net.data,
                  no.network.data)
names(all.data)
all.data <- all.data[, -c(4,7,8,9,10,11,14)]

# x11()
# plot(all.data)

crit.F <- .975
n.time.steps <- 40
n.runs <- nrow(all.data)/n.time.steps

boxplot(F.ref.2009 ~ net.spread, data = all.data)

plot(F.ref.2009 ~ time.step, 
     all.data,
     ylim = c(0,0.8),
     xlim = c(0, n.time.steps))


par(mfrow = c(2,2))
# no network no traffic in resistance layer====
no.net <- all.data %>%
  dplyr::filter(net.spread == FALSE) %>%
  dplyr::filter(traffic == "no")

for(n.r in 1:(nrow(no.net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
no.net$run <- r.id

summary.output <- data.frame(F.ref.1989.ts = 1:(nrow(no.net)/n.time.steps),
                             F.ref.1999.ts = 1:(nrow(no.net)/n.time.steps),
                             F.ref.2009.ts = 1:(nrow(no.net)/n.time.steps),
                             
                             F.ref.1989.F = 1:(nrow(no.net)/n.time.steps),
                             F.ref.1999.F = 1:(nrow(no.net)/n.time.steps),
                             F.ref.2009.F = 1:(nrow(no.net)/n.time.steps),
                             
                             min.tr.quantile = 1:(nrow(no.net)/n.time.steps),
                             max.dist.quantile = 1:(nrow(no.net)/n.time.steps),
                             net.spread = 1:(nrow(no.net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(no.net)/n.time.steps))
)

for(i.d in 1:length(unique(no.net$run))){
  
  slice <- no.net %>% 
    dplyr::filter(run == unique(no.net$run)[i.d])
  summary.output$F.ref.1989.ts[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$time.step
  summary.output$F.ref.1999.ts[i.d] <- slice[min(which(slice$F.ref.1999 >= crit.F * max(slice$F.ref.1999))),]$time.step
  summary.output$F.ref.2009.ts[i.d] <- slice[min(which(slice$F.ref.2009 >= crit.F * max(slice$F.ref.2009))),]$time.step
  
  summary.output$min.tr.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$min.tr.quantile
  summary.output$max.dist.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$max.dist.quantile
  summary.output$net.spread[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$net.spread
  
  summary.output$F.ref.1989.F[i.d] <- crit.F * max(slice$F.ref.1989)
  summary.output$F.ref.1999.F[i.d] <- crit.F * max(slice$F.ref.1999)
  summary.output$F.ref.2009.F[i.d] <- crit.F * max(slice$F.ref.2009)
  
  summary.output$run[i.d] <- unique(no.net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.ref.1999.ts - summary.output$F.ref.1989.ts # mean: 23, sd: 3.95 
summary.output$dec.2 <- summary.output$F.ref.2009.ts - summary.output$F.ref.1999.ts # mean: 2, sd: 0.474

no.net.no.traffic.performance <- summary.output$F.ref.2009.F
no.net.no.traffic.summary <- summary.output

plot(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.7),
     xlim = c(0,n.time.steps),
     main = "without network, without traffic",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1989.ts) - sd(summary.output$F.ref.1989.ts),
            mean(summary.output$F.ref.1989.ts) + sd(summary.output$F.ref.1989.ts)),
      y = c(mean(summary.output$F.ref.1989.F), mean(summary.output$F.ref.1989.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1989.F) - sd(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1989.F) + sd(summary.output$F.ref.1989.F)),
      x = c(mean(summary.output$F.ref.1989.ts), mean(summary.output$F.ref.1989.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F) + 0.05,
     label = "1989",
     col = "#332288")

points(x = mean(summary.output$F.ref.1999.ts),
       y = mean(summary.output$F.ref.1999.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.1999.ts) - sd(summary.output$F.ref.1999.ts),
            mean(summary.output$F.ref.1999.ts) + sd(summary.output$F.ref.1999.ts)),
      y = c(mean(summary.output$F.ref.1999.F), mean(summary.output$F.ref.1999.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1999.F) - sd(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.1999.F) + sd(summary.output$F.ref.1999.F)),
      x = c(mean(summary.output$F.ref.1999.ts), mean(summary.output$F.ref.1999.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.ref.1999.ts)-.5,
     y = mean(summary.output$F.ref.1999.F) - 0.05,
     col = "#117733",
     label = "1999")

points(x = mean(summary.output$F.ref.2009.ts),
       y = mean(summary.output$F.ref.2009.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2009.ts) - sd(summary.output$F.ref.2009.ts),
            mean(summary.output$F.ref.2009.ts) + sd(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.2009.F), mean(summary.output$F.ref.2009.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2009.F) - sd(summary.output$F.ref.2009.F),
            mean(summary.output$F.ref.2009.F) + sd(summary.output$F.ref.2009.F)),
      x = c(mean(summary.output$F.ref.2009.ts), mean(summary.output$F.ref.2009.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2009.ts)+.5,
     y = mean(summary.output$F.ref.2009.F) - 0.05,
     col = "#44AA99",
     label = "2009")

lines(x = c(x = mean(summary.output$F.ref.1989.ts),
            x = mean(summary.output$F.ref.1999.ts),
            x = mean(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.2009.F)),
      lty = 3
)

# no network but traffic in resistance layer ====
no.net <- all.data %>%
  dplyr::filter(net.spread == FALSE) %>%
  dplyr::filter(traffic == "yes")

for(n.r in 1:(nrow(no.net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
no.net$run <- r.id

summary.output <- data.frame(F.ref.1989.ts = 1:(nrow(no.net)/n.time.steps),
                             F.ref.1999.ts = 1:(nrow(no.net)/n.time.steps),
                             F.ref.2009.ts = 1:(nrow(no.net)/n.time.steps),
                             
                             F.ref.1989.F = 1:(nrow(no.net)/n.time.steps),
                             F.ref.1999.F = 1:(nrow(no.net)/n.time.steps),
                             F.ref.2009.F = 1:(nrow(no.net)/n.time.steps),
                             
                             min.tr.quantile = 1:(nrow(no.net)/n.time.steps),
                             max.dist.quantile = 1:(nrow(no.net)/n.time.steps),
                             net.spread = 1:(nrow(no.net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(no.net)/n.time.steps))
)

for(i.d in 1:length(unique(no.net$run))){
  
  slice <- no.net %>% 
    dplyr::filter(run == unique(no.net$run)[i.d])
  summary.output$F.ref.1989.ts[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$time.step
  summary.output$F.ref.1999.ts[i.d] <- slice[min(which(slice$F.ref.1999 >= crit.F * max(slice$F.ref.1999))),]$time.step
  summary.output$F.ref.2009.ts[i.d] <- slice[min(which(slice$F.ref.2009 >= crit.F * max(slice$F.ref.2009))),]$time.step
  
  summary.output$min.tr.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$min.tr.quantile
  summary.output$max.dist.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$max.dist.quantile
  summary.output$net.spread[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$net.spread
  
  summary.output$F.ref.1989.F[i.d] <- crit.F * max(slice$F.ref.1989)
  summary.output$F.ref.1999.F[i.d] <- crit.F * max(slice$F.ref.1999)
  summary.output$F.ref.2009.F[i.d] <- crit.F * max(slice$F.ref.2009)
  
  summary.output$run[i.d] <- unique(no.net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.ref.1999.ts - summary.output$F.ref.1989.ts # mean: 23, sd: 3.95 
summary.output$dec.2 <- summary.output$F.ref.2009.ts - summary.output$F.ref.1999.ts # mean: 2, sd: 0.474

no.net.but.traffic.performance <- summary.output$F.ref.2009.F
no.net.but.traffic.summary <- summary.output

plot(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.8),
     xlim = c(0,n.time.steps),
     main = "without network, with traffic",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1989.ts) - sd(summary.output$F.ref.1989.ts),
            mean(summary.output$F.ref.1989.ts) + sd(summary.output$F.ref.1989.ts)),
      y = c(mean(summary.output$F.ref.1989.F), mean(summary.output$F.ref.1989.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1989.F) - sd(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1989.F) + sd(summary.output$F.ref.1989.F)),
      x = c(mean(summary.output$F.ref.1989.ts), mean(summary.output$F.ref.1989.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F) + 0.05,
     label = "1989",
     col = "#332288")

points(x = mean(summary.output$F.ref.1999.ts),
       y = mean(summary.output$F.ref.1999.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.1999.ts) - sd(summary.output$F.ref.1999.ts),
            mean(summary.output$F.ref.1999.ts) + sd(summary.output$F.ref.1999.ts)),
      y = c(mean(summary.output$F.ref.1999.F), mean(summary.output$F.ref.1999.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1999.F) - sd(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.1999.F) + sd(summary.output$F.ref.1999.F)),
      x = c(mean(summary.output$F.ref.1999.ts), mean(summary.output$F.ref.1999.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.ref.1999.ts)-.5,
     y = mean(summary.output$F.ref.1999.F) - 0.05,
     col = "#117733",
     label = "1999")

points(x = mean(summary.output$F.ref.2009.ts),
       y = mean(summary.output$F.ref.2009.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2009.ts) - sd(summary.output$F.ref.2009.ts),
            mean(summary.output$F.ref.2009.ts) + sd(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.2009.F), mean(summary.output$F.ref.2009.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2009.F) - sd(summary.output$F.ref.2009.F),
            mean(summary.output$F.ref.2009.F) + sd(summary.output$F.ref.2009.F)),
      x = c(mean(summary.output$F.ref.2009.ts), mean(summary.output$F.ref.2009.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2009.ts)+.5,
     y = mean(summary.output$F.ref.2009.F) - 0.05,
     col = "#44AA99",
     label = "2009")

lines(x = c(x = mean(summary.output$F.ref.1989.ts),
            x = mean(summary.output$F.ref.1999.ts),
            x = mean(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.2009.F)),
      lty = 3
)

# network, no traffic in resistance layer ====
net <- all.data %>%
  dplyr::filter(net.spread == TRUE) %>%
  dplyr::filter(traffic == "no")

for(n.r in 1:(nrow(net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
net$run <- r.id

summary.output <- data.frame(F.ref.1989.ts = 1:(nrow(net)/n.time.steps),
                             F.ref.1999.ts = 1:(nrow(net)/n.time.steps),
                             F.ref.2009.ts = 1:(nrow(net)/n.time.steps),
                             
                             F.ref.1989.F = 1:(nrow(net)/n.time.steps),
                             F.ref.1999.F = 1:(nrow(net)/n.time.steps),
                             F.ref.2009.F = 1:(nrow(net)/n.time.steps),
                             
                             min.tr.quantile = 1:(nrow(net)/n.time.steps),
                             max.dist.quantile = 1:(nrow(net)/n.time.steps),
                             net.spread = 1:(nrow(net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(net)/n.time.steps))
)

for(i.d in 1:length(unique(net$run))){
  
  slice <- net %>% 
    dplyr::filter(run == unique(net$run)[i.d])
  summary.output$F.ref.1989.ts[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$time.step
  summary.output$F.ref.1999.ts[i.d] <- slice[min(which(slice$F.ref.1999 >= crit.F * max(slice$F.ref.1999))),]$time.step
  summary.output$F.ref.2009.ts[i.d] <- slice[min(which(slice$F.ref.2009 >= crit.F * max(slice$F.ref.2009))),]$time.step
  
  summary.output$min.tr.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$min.tr.quantile
  summary.output$max.dist.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$max.dist.quantile
  summary.output$net.spread[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$net.spread
  
  summary.output$F.ref.1989.F[i.d] <- crit.F * max(slice$F.ref.1989)
  summary.output$F.ref.1999.F[i.d] <- crit.F * max(slice$F.ref.1999)
  summary.output$F.ref.2009.F[i.d] <- crit.F * max(slice$F.ref.2009)
  
  summary.output$run[i.d] <- unique(net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.ref.1999.ts - summary.output$F.ref.1989.ts # mean: 14.26, sd: 10.06 
summary.output$dec.2 <- summary.output$F.ref.2009.ts - summary.output$F.ref.1999.ts # mean: 2.95, sd: 1.07

net.no.traffic.performance <- summary.output$F.ref.2009.F
net.no.traffic.summary <- summary.output


plot(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.9),
     xlim = c(0,n.time.steps),
     main = "with network, without traffic",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1989.ts) - sd(summary.output$F.ref.1989.ts),
            mean(summary.output$F.ref.1989.ts) + sd(summary.output$F.ref.1989.ts)),
      y = c(mean(summary.output$F.ref.1989.F), mean(summary.output$F.ref.1989.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1989.F) - sd(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1989.F) + sd(summary.output$F.ref.1989.F)),
      x = c(mean(summary.output$F.ref.1989.ts), mean(summary.output$F.ref.1989.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F) + 0.05,
     label = "1989",
     col = "#332288")

points(x = mean(summary.output$F.ref.1999.ts),
       y = mean(summary.output$F.ref.1999.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.1999.ts) - sd(summary.output$F.ref.1999.ts),
            mean(summary.output$F.ref.1999.ts) + sd(summary.output$F.ref.1999.ts)),
      y = c(mean(summary.output$F.ref.1999.F), mean(summary.output$F.ref.1999.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1999.F) - sd(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.1999.F) + sd(summary.output$F.ref.1999.F)),
      x = c(mean(summary.output$F.ref.1999.ts), mean(summary.output$F.ref.1999.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.ref.1999.ts)-.5,
     y = mean(summary.output$F.ref.1999.F) - 0.05,
     col = "#117733",
     label = "1999")

points(x = mean(summary.output$F.ref.2009.ts),
       y = mean(summary.output$F.ref.2009.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2009.ts) - sd(summary.output$F.ref.2009.ts),
            mean(summary.output$F.ref.2009.ts) + sd(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.2009.F), mean(summary.output$F.ref.2009.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2009.F) - sd(summary.output$F.ref.2009.F),
            mean(summary.output$F.ref.2009.F) + sd(summary.output$F.ref.2009.F)),
      x = c(mean(summary.output$F.ref.2009.ts), mean(summary.output$F.ref.2009.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2009.ts)+.5,
     y = mean(summary.output$F.ref.2009.F) - 0.05,
     col = "#44AA99",
     label = "2009")
lines(x = c(x = mean(summary.output$F.ref.1989.ts),
            x = mean(summary.output$F.ref.1999.ts),
            x = mean(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.2009.F)),
      lty = 3
)

# network and traffic in resistance layer ====
net <- all.data %>%
  dplyr::filter(net.spread == TRUE) %>%
  dplyr::filter(traffic == "yes")

for(n.r in 1:(nrow(net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
net$run <- r.id

summary.output <- data.frame(F.ref.1989.ts = 1:(nrow(net)/n.time.steps),
                             F.ref.1999.ts = 1:(nrow(net)/n.time.steps),
                             F.ref.2009.ts = 1:(nrow(net)/n.time.steps),
                             
                             F.ref.1989.F = 1:(nrow(net)/n.time.steps),
                             F.ref.1999.F = 1:(nrow(net)/n.time.steps),
                             F.ref.2009.F = 1:(nrow(net)/n.time.steps),
                             
                             min.tr.quantile = 1:(nrow(net)/n.time.steps),
                             max.dist.quantile = 1:(nrow(net)/n.time.steps),
                             net.spread = 1:(nrow(net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(net)/n.time.steps))
)

for(i.d in 1:length(unique(net$run))){
  
  slice <- net %>% 
    dplyr::filter(run == unique(net$run)[i.d])
  summary.output$F.ref.1989.ts[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$time.step
  summary.output$F.ref.1999.ts[i.d] <- slice[min(which(slice$F.ref.1999 >= crit.F * max(slice$F.ref.1999))),]$time.step
  summary.output$F.ref.2009.ts[i.d] <- slice[min(which(slice$F.ref.2009 >= crit.F * max(slice$F.ref.2009))),]$time.step
  
  summary.output$min.tr.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$min.tr.quantile
  summary.output$max.dist.quantile[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$max.dist.quantile
  summary.output$net.spread[i.d] <- slice[min(which(slice$F.ref.1989 >= crit.F * max(slice$F.ref.1989))),]$net.spread
  
  summary.output$F.ref.1989.F[i.d] <- crit.F * max(slice$F.ref.1989)
  summary.output$F.ref.1999.F[i.d] <- crit.F * max(slice$F.ref.1999)
  summary.output$F.ref.2009.F[i.d] <- crit.F * max(slice$F.ref.2009)
  
  summary.output$run[i.d] <- unique(net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.ref.1999.ts - summary.output$F.ref.1989.ts # mean: 14.26, sd: 10.06 
summary.output$dec.2 <- summary.output$F.ref.2009.ts - summary.output$F.ref.1999.ts # mean: 2.95, sd: 1.07

net.and.traffic.performance <- summary.output$F.ref.2009.F
net.and.traffic.summary <- summary.output

plot(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.9),
     xlim = c(0,n.time.steps),
     main = "with network, with traffic",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1989.ts) - sd(summary.output$F.ref.1989.ts),
            mean(summary.output$F.ref.1989.ts) + sd(summary.output$F.ref.1989.ts)),
      y = c(mean(summary.output$F.ref.1989.F), mean(summary.output$F.ref.1989.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1989.F) - sd(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1989.F) + sd(summary.output$F.ref.1989.F)),
      x = c(mean(summary.output$F.ref.1989.ts), mean(summary.output$F.ref.1989.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1989.ts),
     y = mean(summary.output$F.ref.1989.F) + 0.05,
     label = "1989",
     col = "#332288")

points(x = mean(summary.output$F.ref.1999.ts),
       y = mean(summary.output$F.ref.1999.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.1999.ts) - sd(summary.output$F.ref.1999.ts),
            mean(summary.output$F.ref.1999.ts) + sd(summary.output$F.ref.1999.ts)),
      y = c(mean(summary.output$F.ref.1999.F), mean(summary.output$F.ref.1999.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1999.F) - sd(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.1999.F) + sd(summary.output$F.ref.1999.F)),
      x = c(mean(summary.output$F.ref.1999.ts), mean(summary.output$F.ref.1999.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.ref.1999.ts)-.5,
     y = mean(summary.output$F.ref.1999.F) - 0.05,
     col = "#117733",
     label = "1999")

points(x = mean(summary.output$F.ref.2009.ts),
       y = mean(summary.output$F.ref.2009.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2009.ts) - sd(summary.output$F.ref.2009.ts),
            mean(summary.output$F.ref.2009.ts) + sd(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.2009.F), mean(summary.output$F.ref.2009.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2009.F) - sd(summary.output$F.ref.2009.F),
            mean(summary.output$F.ref.2009.F) + sd(summary.output$F.ref.2009.F)),
      x = c(mean(summary.output$F.ref.2009.ts), mean(summary.output$F.ref.2009.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2009.ts)+.5,
     y = mean(summary.output$F.ref.2009.F) - 0.05,
     col = "#44AA99",
     label = "2009")
lines(x = c(x = mean(summary.output$F.ref.1989.ts),
            x = mean(summary.output$F.ref.1999.ts),
            x = mean(summary.output$F.ref.2009.ts)),
      y = c(mean(summary.output$F.ref.1989.F),
            mean(summary.output$F.ref.1999.F),
            mean(summary.output$F.ref.2009.F)),
      lty = 3
)

# temporal resolution: ====
plot(F.ref.2009.ts ~ F.ref.1999.ts, no.net.summary, ylim = c(5,40), xlim = c(0,40), main = "no network")
plot(F.ref.2009.ts ~ F.ref.1999.ts, net.summary, ylim = c(5,40), xlim = c(0,40), main = "network")

plot(dec.2 ~ dec.1, no.net.summary, ylim = c(0,10), xlim = c(0,35), main = "no network")
plot(dec.2 ~ dec.1, net.summary, ylim = c(0,10), xlim = c(0,40), main = "network")

mean(no.net.no.traffic.summary$F.ref.2009.ts) - mean(no.net.no.traffic.summary$F.ref.1999.ts)
mean(no.net.no.traffic.summary$F.ref.1999.ts) - mean(no.net.no.traffic.summary$F.ref.1989.ts)
sd(no.net.no.traffic.summary$F.ref.2009.ts) - mean(no.net.no.traffic.summary$F.ref.1999.ts)
sd(no.net.no.traffic.summary$F.ref.1999.ts) - mean(no.net.no.traffic.summary$F.ref.1989.ts)

mean(no.net.but.traffic.summary$F.ref.2009.ts) - mean(no.net.but.traffic.summary$F.ref.1999.ts)
mean(no.net.but.traffic.summary$F.ref.1999.ts) - mean(no.net.but.traffic.summary$F.ref.1989.ts)
sd(no.net.but.traffic.summary$F.ref.2009.ts) - mean(no.net.but.traffic.summary$F.ref.1999.ts)
sd(no.net.but.traffic.summary$F.ref.1999.ts) - mean(no.net.but.traffic.summary$F.ref.1989.ts)

mean(net.no.traffic.summary$F.ref.2009.ts) - mean(net.no.traffic.summary$F.ref.1999.ts)
mean(net.no.traffic.summary$F.ref.1999.ts) - mean(net.no.traffic.summary$F.ref.1989.ts)
sd(net.no.traffic.summary$F.ref.2009.ts) - mean(net.no.traffic.summary$F.ref.1999.ts)
sd(net.no.traffic.summary$F.ref.1999.ts) - mean(net.no.traffic.summary$F.ref.1989.ts)

mean(net.and.traffic.summary$F.ref.2009.ts) - mean(net.and.traffic.summary$F.ref.1999.ts)
mean(net.and.traffic.summary$F.ref.1999.ts) - mean(net.and.traffic.summary$F.ref.1989.ts)
sd(net.and.traffic.summary$F.ref.2009.ts) - mean(net.and.traffic.summary$F.ref.1999.ts)
sd(net.and.traffic.summary$F.ref.1999.ts) - mean(net.and.traffic.summary$F.ref.1989.ts)

# t.test and boxplot for performance analysis ====
no.net.no.traffic.summary$network <- FALSE
no.net.no.traffic.summary$traffic <- FALSE
no.net.no.traffic.summary$group <- "no.net.no.traffic"

no.net.but.traffic.summary$network <- FALSE
no.net.but.traffic.summary$traffic <- TRUE
no.net.but.traffic.summary$group <- "no.net.but.traffic"

net.no.traffic.summary$network <- TRUE
net.no.traffic.summary$traffic <- FALSE
net.no.traffic.summary$group <- "net.no.traffic"

net.and.traffic.summary$network <- TRUE
net.and.traffic.summary$traffic <- TRUE
net.and.traffic.summary$group <- "net.and.traffic"

performance.data <- rbind(no.net.no.traffic.summary,
                          no.net.but.traffic.summary,
                          net.no.traffic.summary,
                          net.and.traffic.summary)

par(mfrow = c(1,1))
boxplot(F.ref.2009.F ~ group,
        performance.data,
        ylim = c(0,.8))

mod <- lm(F.ref.2009.F ~ group,
          performance.data)

resid <- residuals(mod)
shapiro.test(resid)

car::leveneTest(F.ref.2009.F ~ group, data = performance.data, center = median) 

oneway.test(F.ref.2009.F ~ group,
       performance.data,
       var.equal = FALSE)

rstatix::games_howell_test(F.ref.2009.F ~ group, data = performance.data)
