library(dplyr)
# all.data <- read.csv("C:/Users/phili/Nextcloud/Predictive Aliens/data/simulation output/tapinoma magnum/temporal.parameter.estimation.csv")
all.data <- read.csv("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/data/simulation output/tapinoma magnum/temporal.parameter.estimation.ua.suit.mask.0.35.raster.aggregated.by.10.csv")
all.data <- rename(all.data,
                   F.2013.150km.radius = F.2013.10km.150km.radius)
all.data <- rename(all.data,
                   F.2019.150km.radius = F.2019.10km.150km.radius)
all.data <- rename(all.data,
                   F.2025.150km.radius = F.2025.10km.150km.radius)

crit.F <- .975
n.time.steps <- 60
n.runs <- 108

boxplot(F.2025.150km.radius ~ net.spread, data = all.data)

par(mfrow = c(1,2))
plot(F.2025.150km.radius ~ time.step, all.data,
     ylim = c(0,0.3),
     xlim = c(0,n.time.steps))

net <- all.data %>% 
  dplyr::filter(net.spread == TRUE)
no.net <- all.data %>% 
  dplyr::filter(net.spread == FALSE)

plot(F.2025.150km.radius ~ time.step, 
     data = no.net, 
     ylim = c(0,0.3),
     xlim = c(0,n.time.steps),
     col = "green")
points(F.2025.150km.radius ~ time.step, 
     data = net, 
     ylim = c(0,0.3),
     xlim = c(0,n.time.steps),
      col = "orange")


par(mfrow = c(1,2))


# network not allowed ====
for(n.r in 1:(nrow(no.net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
no.net$run <- r.id

summary.output <- data.frame(F.2013.10km.ts = 1:(nrow(no.net)/n.time.steps),
                             F.2019.10km.ts = 1:(nrow(no.net)/n.time.steps),
                             F.2025.10km.ts = 1:(nrow(no.net)/n.time.steps),
                             F.2013.150km.radius.ts = 1:(nrow(no.net)/n.time.steps),
                             F.2019.150km.radius.ts = 1:(nrow(no.net)/n.time.steps),
                             F.2025.150km.radius.ts = 1:(nrow(no.net)/n.time.steps),
                             
                             F.2013.10km.F = 1:(nrow(no.net)/n.time.steps),
                             F.2019.10km.F = 1:(nrow(no.net)/n.time.steps),
                             F.2025.10km.F = 1:(nrow(no.net)/n.time.steps),
                             F.2013.150km.radius.F = 1:(nrow(no.net)/n.time.steps),
                             F.2019.150km.radius.F = 1:(nrow(no.net)/n.time.steps),
                             F.2025.150km.radius.F = 1:(nrow(no.net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(no.net)/n.time.steps))
)

for(i.d in 1:length(unique(no.net$run))){

  slice <- no.net %>% 
    dplyr::filter(run == unique(no.net$run)[i.d])
  summary.output$F.2013.10km.ts[i.d] <- slice[min(which(slice$F.2013.10km >= crit.F * max(slice$F.2013.10km))),]$time.step
  summary.output$F.2019.10km.ts[i.d] <- slice[min(which(slice$F.2019.10km >= crit.F * max(slice$F.2019.10km))),]$time.step
  summary.output$F.2025.10km.ts[i.d] <- slice[min(which(slice$F.2025.10km >= crit.F * max(slice$F.2025.10km))),]$time.step
  summary.output$F.2013.150km.radius.ts[i.d] <- slice[min(which(slice$F.2013.150km.radius >= crit.F * max(slice$F.2013.150km.radius))),]$time.step
  summary.output$F.2019.150km.radius.ts[i.d] <- slice[min(which(slice$F.2019.150km.radius >= crit.F * max(slice$F.2019.150km.radius))),]$time.step
  summary.output$F.2025.150km.radius.ts[i.d] <- slice[min(which(slice$F.2025.150km.radius >= crit.F * max(slice$F.2025.150km.radius))),]$time.step
  
  summary.output$F.2013.10km.F[i.d] <- crit.F * max(slice$F.2013.10km)
  summary.output$F.2019.10km.F[i.d] <- crit.F * max(slice$F.2019.10km)
  summary.output$F.2025.10km.F[i.d] <- crit.F * max(slice$F.2025.10km)
  summary.output$F.2013.150km.radius.F[i.d] <- crit.F * max(slice$F.2013.150km.radius)
  summary.output$F.2019.150km.radius.F[i.d] <- crit.F * max(slice$F.2019.150km.radius)
  summary.output$F.2025.150km.radius.F[i.d] <- crit.F * max(slice$F.2025.150km.radius)
  
  summary.output$run[i.d] <- unique(no.net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.2019.150km.radius.ts - summary.output$F.2013.150km.radius.ts # mean: 8.56, sd: 9.58 
summary.output$dec.2 <- summary.output$F.2025.150km.radius.ts - summary.output$F.2019.150km.radius.ts # mean: 4.67, sd: 8.6

no.net.performance <- summary.output$F.2025.150km.radius.F

plot(x = mean(summary.output$F.2013.10km.ts),
     y = mean(summary.output$F.2013.10km.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.2),
     xlim = c(0,n.time.steps + 10),
     main = "without network",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.2013.10km.ts) - sd(summary.output$F.2013.10km.ts),
            mean(summary.output$F.2013.10km.ts) + sd(summary.output$F.2013.10km.ts)),
      y = c(mean(summary.output$F.2013.10km.F), mean(summary.output$F.2013.10km.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.2013.10km.F) - sd(summary.output$F.2013.10km.F),
            mean(summary.output$F.2013.10km.F) + sd(summary.output$F.2013.10km.F)),
      x = c(mean(summary.output$F.2013.10km.ts), mean(summary.output$F.2013.10km.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.2013.10km.ts),
     y = mean(summary.output$F.2013.10km.F) + 0.05,
     label = "2013.10km",
     col = "#332288")

points(x = mean(summary.output$F.2019.10km.ts),
       y = mean(summary.output$F.2019.10km.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2019.10km.ts) - sd(summary.output$F.2019.10km.ts),
            mean(summary.output$F.2019.10km.ts) + sd(summary.output$F.2019.10km.ts)),
      y = c(mean(summary.output$F.2019.10km.F), mean(summary.output$F.2019.10km.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.2019.10km.F) - sd(summary.output$F.2019.10km.F),
            mean(summary.output$F.2019.10km.F) + sd(summary.output$F.2019.10km.F)),
      x = c(mean(summary.output$F.2019.10km.ts), mean(summary.output$F.2019.10km.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.2019.10km.ts)-.5,
     y = mean(summary.output$F.2019.10km.F) - 0.05,
     col = "#117733",
     label = "2019.10km")

points(x = mean(summary.output$F.2025.10km.ts),
       y = mean(summary.output$F.2025.10km.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2025.10km.ts) - sd(summary.output$F.2025.10km.ts),
            mean(summary.output$F.2025.10km.ts) + sd(summary.output$F.2025.10km.ts)),
      y = c(mean(summary.output$F.2025.10km.F), mean(summary.output$F.2025.10km.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.2025.10km.F) - sd(summary.output$F.2025.10km.F),
            mean(summary.output$F.2025.10km.F) + sd(summary.output$F.2025.10km.F)),
      x = c(mean(summary.output$F.2025.10km.ts), mean(summary.output$F.2025.10km.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.2025.10km.ts)+.5,
     y = mean(summary.output$F.2025.10km.F) - 0.05,
     col = "#44AA99",
     label = "2025.10km")

lines(x = c(x = mean(summary.output$F.2013.10km.ts),
            x = mean(summary.output$F.2019.10km.ts),
            x = mean(summary.output$F.2025.10km.ts)),
      y = c(mean(summary.output$F.2013.10km.F),
            mean(summary.output$F.2019.10km.F),
            mean(summary.output$F.2025.10km.F)),
      lty = 3
)


plot(x = mean(summary.output$F.2013.150km.radius.ts),
     y = mean(summary.output$F.2013.150km.radius.F),
     col = "#88CCEE",
     pch = 19,
     lwd = 2,
     ylim = c(0,.2),
     xlim = c(0,n.time.steps + 10),
     main = "without network",
     ylab = "F-score",
     xlab = "time.step")

lines(x = c(mean(summary.output$F.2013.150km.radius.ts) - sd(summary.output$F.2013.150km.radius.ts),
            mean(summary.output$F.2013.150km.radius.ts) + sd(summary.output$F.2013.150km.radius.ts)),
      y = c(mean(summary.output$F.2013.150km.radius.F), mean(summary.output$F.2013.150km.radius.F)),
      col = "#88CCEE",
      lwd = 2)
lines(y = c(mean(summary.output$F.2013.150km.radius.F) - sd(summary.output$F.2013.150km.radius.F),
            mean(summary.output$F.2013.150km.radius.F) + sd(summary.output$F.2013.150km.radius.F)),
      x = c(mean(summary.output$F.2013.150km.radius.ts), mean(summary.output$F.2013.150km.radius.ts)),
      col = "#88CCEE",
      lwd = 2)
text(x = mean(summary.output$F.2013.150km.radius.ts),
     y = mean(summary.output$F.2013.150km.radius.F) + 0.01,
     col = "#88CCEE",
     label = "2013")

points(x = mean(summary.output$F.2019.150km.radius.ts),
       y = mean(summary.output$F.2019.150km.radius.F),
       col = "#DDCC77",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2019.150km.radius.ts) - sd(summary.output$F.2019.150km.radius.ts),
            mean(summary.output$F.2019.150km.radius.ts) + sd(summary.output$F.2019.150km.radius.ts)),
      y = c(mean(summary.output$F.2019.150km.radius.F), mean(summary.output$F.2019.150km.radius.F)),
      col = "#DDCC77",
      lwd = 2)
lines(y = c(mean(summary.output$F.2019.150km.radius.F) - sd(summary.output$F.2019.150km.radius.F),
            mean(summary.output$F.2019.150km.radius.F) + sd(summary.output$F.2019.150km.radius.F)),
      x = c(mean(summary.output$F.2019.150km.radius.ts), mean(summary.output$F.2019.150km.radius.ts)),
      col = "#DDCC77",
      lwd = 2)
text(x = mean(summary.output$F.2019.150km.radius.ts),
     y = mean(summary.output$F.2019.150km.radius.F) + 0.01,
     col = "#DDCC77",
     label = "2019")


points(x = mean(summary.output$F.2025.150km.radius.ts),
       y = mean(summary.output$F.2025.150km.radius.F),
       col = "#CC6677",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2025.150km.radius.ts) - sd(summary.output$F.2025.150km.radius.ts),
            mean(summary.output$F.2025.150km.radius.ts) + sd(summary.output$F.2025.150km.radius.ts)),
      y = c(mean(summary.output$F.2025.150km.radius.F), mean(summary.output$F.2025.150km.radius.F)),
      col = "#CC6677",
      lwd = 2)
lines(y = c(mean(summary.output$F.2025.150km.radius.F) - sd(summary.output$F.2025.150km.radius.F),
            mean(summary.output$F.2025.150km.radius.F) + sd(summary.output$F.2025.150km.radius.F)),
      x = c(mean(summary.output$F.2025.150km.radius.ts), mean(summary.output$F.2025.150km.radius.ts)),
      col = "#CC6677",
      lwd = 2)
text(x = mean(summary.output$F.2025.150km.radius.ts),
     y = mean(summary.output$F.2025.150km.radius.F) - 0.01,
     col = "#CC6677",
     label = "2025")

lines(x = c(x = mean(summary.output$F.2013.150km.radius.ts),
            x = mean(summary.output$F.2019.150km.radius.ts),
            x = mean(summary.output$F.2025.150km.radius.ts)),
      y = c(mean(summary.output$F.2013.150km.radius.F),
            mean(summary.output$F.2019.150km.radius.F),
            mean(summary.output$F.2025.150km.radius.F)),
      lty = 3
      )


# network allowed ====
for(n.r in 1:(nrow(net)/n.time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), n.time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), n.time.steps))
    r.id <- c(r.id, x)
  }
}
net$run <- r.id

summary.output <- data.frame(F.2013.10km.ts = 1:(nrow(net)/n.time.steps),
                             F.2019.10km.ts = 1:(nrow(net)/n.time.steps),
                             F.2025.10km.ts = 1:(nrow(net)/n.time.steps),
                             F.2013.150km.radius.ts = 1:(nrow(net)/n.time.steps),
                             F.2019.150km.radius.ts = 1:(nrow(net)/n.time.steps),
                             F.2025.150km.radius.ts = 1:(nrow(net)/n.time.steps),
                             
                             F.2013.10km.F = 1:(nrow(net)/n.time.steps),
                             F.2019.10km.F = 1:(nrow(net)/n.time.steps),
                             F.2025.10km.F = 1:(nrow(net)/n.time.steps),
                             F.2013.150km.radius.F = 1:(nrow(net)/n.time.steps),
                             F.2019.150km.radius.F = 1:(nrow(net)/n.time.steps),
                             F.2025.150km.radius.F = 1:(nrow(net)/n.time.steps),
                             
                             run = paste0("run.", 1:(nrow(net)/n.time.steps))
)

for(i.d in 1:length(unique(net$run))){

  slice <- net %>% 
    dplyr::filter(run == unique(net$run)[i.d])
  summary.output$F.2013.10km.ts[i.d] <- slice[min(which(slice$F.2013.10km >= crit.F * max(slice$F.2013.10km))),]$time.step
  summary.output$F.2019.10km.ts[i.d] <- slice[min(which(slice$F.2019.10km >= crit.F * max(slice$F.2019.10km))),]$time.step
  summary.output$F.2025.10km.ts[i.d] <- slice[min(which(slice$F.2025.10km >= crit.F * max(slice$F.2025.10km))),]$time.step
  summary.output$F.2013.150km.radius.ts[i.d] <- slice[min(which(slice$F.2013.150km.radius >= crit.F * max(slice$F.2013.150km.radius))),]$time.step
  summary.output$F.2019.150km.radius.ts[i.d] <- slice[min(which(slice$F.2019.150km.radius >= crit.F * max(slice$F.2019.150km.radius))),]$time.step
  summary.output$F.2025.150km.radius.ts[i.d] <- slice[min(which(slice$F.2025.150km.radius >= crit.F * max(slice$F.2025.150km.radius))),]$time.step
  
  summary.output$F.2013.10km.F[i.d] <- crit.F * max(slice$F.2013.10km)
  summary.output$F.2019.10km.F[i.d] <- crit.F * max(slice$F.2019.10km)
  summary.output$F.2025.10km.F[i.d] <- crit.F * max(slice$F.2025.10km)
  summary.output$F.2013.150km.radius.F[i.d] <- crit.F * max(slice$F.2013.150km.radius)
  summary.output$F.2019.150km.radius.F[i.d] <- crit.F * max(slice$F.2019.150km.radius)
  summary.output$F.2025.150km.radius.F[i.d] <- crit.F * max(slice$F.2025.150km.radius)
  
  summary.output$run[i.d] <- unique(net$run)[i.d]
}

summary.output$dec.1 <- summary.output$F.2019.150km.radius.ts - summary.output$F.2013.150km.radius.ts # mean: 10.58, sd: 12.10 
summary.output$dec.2 <- summary.output$F.2025.150km.radius.ts - summary.output$F.2019.150km.radius.ts # mean: 2.99, sd: 7.21

net.performance <- summary.output$F.2025.150km.radius.F
  
plot(x = mean(summary.output$F.2013.10km.ts),
     y = mean(summary.output$F.2013.10km.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.2),
     xlim = c(0, n.time.steps + 10),
     main = "with network",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.2013.10km.ts) - sd(summary.output$F.2013.10km.ts),
            mean(summary.output$F.2013.10km.ts) + sd(summary.output$F.2013.10km.ts)),
      y = c(mean(summary.output$F.2013.10km.F), mean(summary.output$F.2013.10km.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.2013.10km.F) - sd(summary.output$F.2013.10km.F),
            mean(summary.output$F.2013.10km.F) + sd(summary.output$F.2013.10km.F)),
      x = c(mean(summary.output$F.2013.10km.ts), mean(summary.output$F.2013.10km.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.2013.10km.ts),
     y = mean(summary.output$F.2013.10km.F) + 0.05,
     label = "2013.10km",
     col = "#332288")

points(x = mean(summary.output$F.2019.10km.ts),
       y = mean(summary.output$F.2019.10km.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2019.10km.ts) - sd(summary.output$F.2019.10km.ts),
            mean(summary.output$F.2019.10km.ts) + sd(summary.output$F.2019.10km.ts)),
      y = c(mean(summary.output$F.2019.10km.F), mean(summary.output$F.2019.10km.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.2019.10km.F) - sd(summary.output$F.2019.10km.F),
            mean(summary.output$F.2019.10km.F) + sd(summary.output$F.2019.10km.F)),
      x = c(mean(summary.output$F.2019.10km.ts), mean(summary.output$F.2019.10km.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.2019.10km.ts)-.5,
     y = mean(summary.output$F.2019.10km.F) - 0.05,
     col = "#117733",
     label = "2019.10km")

points(x = mean(summary.output$F.2025.10km.ts),
       y = mean(summary.output$F.2025.10km.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2025.10km.ts) - sd(summary.output$F.2025.10km.ts),
            mean(summary.output$F.2025.10km.ts) + sd(summary.output$F.2025.10km.ts)),
      y = c(mean(summary.output$F.2025.10km.F), mean(summary.output$F.2025.10km.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.2025.10km.F) - sd(summary.output$F.2025.10km.F),
            mean(summary.output$F.2025.10km.F) + sd(summary.output$F.2025.10km.F)),
      x = c(mean(summary.output$F.2025.10km.ts), mean(summary.output$F.2025.10km.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.2025.10km.ts)+.5,
     y = mean(summary.output$F.2025.10km.F) - 0.05,
     col = "#44AA99",
     label = "2025.10km")
lines(x = c(x = mean(summary.output$F.2013.10km.ts),
            x = mean(summary.output$F.2019.10km.ts),
            x = mean(summary.output$F.2025.10km.ts)),
      y = c(mean(summary.output$F.2013.10km.F),
            mean(summary.output$F.2019.10km.F),
            mean(summary.output$F.2025.10km.F)),
      lty = 3
)

plot(x = mean(summary.output$F.2013.150km.radius.ts),
     y = mean(summary.output$F.2013.150km.radius.F),
     col = "#88CCEE",
     pch = 19,
     lwd = 2,
     ylim = c(0,.2),
     xlim = c(0, n.time.steps + 10),
     main = "with network",
     ylab = "F-score",
     xlab = "time.step")

lines(x = c(mean(summary.output$F.2013.150km.radius.ts) - sd(summary.output$F.2013.150km.radius.ts),
            mean(summary.output$F.2013.150km.radius.ts) + sd(summary.output$F.2013.150km.radius.ts)),
      y = c(mean(summary.output$F.2013.150km.radius.F), mean(summary.output$F.2013.150km.radius.F)),
      col = "#88CCEE",
      lwd = 2)
lines(y = c(mean(summary.output$F.2013.150km.radius.F) - sd(summary.output$F.2013.150km.radius.F),
            mean(summary.output$F.2013.150km.radius.F) + sd(summary.output$F.2013.150km.radius.F)),
      x = c(mean(summary.output$F.2013.150km.radius.ts), mean(summary.output$F.2013.150km.radius.ts)),
      col = "#88CCEE",
      lwd = 2)
text(x = mean(summary.output$F.2013.150km.radius.ts),
     y = mean(summary.output$F.2013.150km.radius.F) + 0.01,
     col = "#88CCEE",
     label = "2013")

points(x = mean(summary.output$F.2019.150km.radius.ts),
       y = mean(summary.output$F.2019.150km.radius.F),
       col = "#DDCC77",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2019.150km.radius.ts) - sd(summary.output$F.2019.150km.radius.ts),
            mean(summary.output$F.2019.150km.radius.ts) + sd(summary.output$F.2019.150km.radius.ts)),
      y = c(mean(summary.output$F.2019.150km.radius.F), mean(summary.output$F.2019.150km.radius.F)),
      col = "#DDCC77",
      lwd = 2)
lines(y = c(mean(summary.output$F.2019.150km.radius.F) - sd(summary.output$F.2019.150km.radius.F),
            mean(summary.output$F.2019.150km.radius.F) + sd(summary.output$F.2019.150km.radius.F)),
      x = c(mean(summary.output$F.2019.150km.radius.ts), mean(summary.output$F.2019.150km.radius.ts)),
      col = "#DDCC77",
      lwd = 2)
text(x = mean(summary.output$F.2019.150km.radius.ts),
     y = mean(summary.output$F.2019.150km.radius.F) + 0.01,
     col = "#DDCC77",
     label = "2019")


points(x = mean(summary.output$F.2025.150km.radius.ts),
       y = mean(summary.output$F.2025.150km.radius.F),
       col = "#CC6677",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.2025.150km.radius.ts) - sd(summary.output$F.2025.150km.radius.ts),
            mean(summary.output$F.2025.150km.radius.ts) + sd(summary.output$F.2025.150km.radius.ts)),
      y = c(mean(summary.output$F.2025.150km.radius.F), mean(summary.output$F.2025.150km.radius.F)),
      col = "#CC6677",
      lwd = 2)
lines(y = c(mean(summary.output$F.2025.150km.radius.F) - sd(summary.output$F.2025.150km.radius.F),
            mean(summary.output$F.2025.150km.radius.F) + sd(summary.output$F.2025.150km.radius.F)),
      x = c(mean(summary.output$F.2025.150km.radius.ts), mean(summary.output$F.2025.150km.radius.ts)),
      col = "#CC6677",
      lwd = 2)
text(x = mean(summary.output$F.2025.150km.radius.ts),
     y = mean(summary.output$F.2025.150km.radius.F) - 0.01,
     col = "#CC6677",
     label = "2025")

lines(x = c(x = mean(summary.output$F.2013.150km.radius.ts),
            x = mean(summary.output$F.2019.150km.radius.ts),
            x = mean(summary.output$F.2025.150km.radius.ts)),
      y = c(mean(summary.output$F.2013.150km.radius.F),
            mean(summary.output$F.2019.150km.radius.F),
            mean(summary.output$F.2025.150km.radius.F)),
      lty = 3
)

# t.test and boxplot for performance analysis ====
performance.data <- tibble(net.spread = c(rep(FALSE, length(no.net.performance)), 
                                          rep(TRUE, length(net.performance))),
                           F1 = c(no.net.performance,
                                  net.performance))
par(mfrow = c(1,1))
boxplot(F1 ~ net.spread,
        performance.data)

shapiro.test(no.net.performance)
shapiro.test(net.performance)

car::leveneTest(F1 ~ net.spread,
                 performance.data)

wilcox.test(F1 ~ net.spread,
       performance.data)
t.test(F1 ~ net.spread,
            performance.data,
       var.equal = FALSE)

