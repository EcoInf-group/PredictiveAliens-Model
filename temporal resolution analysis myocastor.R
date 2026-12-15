#read and prepare data ====
library(dplyr)
setwd("C:/Users/JLU-SU/Nextcloud/Predictive Aliens/")
no.net.no.water <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.no.waterways.continued.csv")
no.net.water <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.csv")
net.water <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.TRUE.and.water.csv")

no.net.no.water$water <- "no"
no.net.water$water <- "yes"
net.water$water <- "yes"

all.data <- rbind(no.net.no.water,
                  no.net.water,
                  net.water)

boxplot(F.ref.2020 ~ net.spread,
        data = all.data,
        ylab = "F1 (year 2020)",
        main = "Model performance for M. coypus")

boxplot(F.ref.2020 ~ water,
        data = all.data,
        ylab = "F1 (year 2020)",
        main = "Model performance for M. coypus")


crit.F <- .975
time.steps <- 15
n.runs <- nrow(all.data) / time.steps

par(mfrow = c(2,2))

# no network no water ====
no.net <- all.data %>% dplyr::filter(net.spread == FALSE & water == "no")

for(n.r in 1:(nrow(no.net)/time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), time.steps))
    r.id <- c(r.id, x)
  }
}
no.net$run <- r.id

summary.output <- data.frame(F.ref.1990.ts = 1:27,
                             F.ref.2000.ts = 1:27,
                             F.ref.2010.ts = 1:27,
                             F.ref.2020.ts = 1:27,
                             
                             F.ref.1990.F = 1:27,
                             F.ref.2000.F = 1:27,
                             F.ref.2010.F = 1:27,
                             F.ref.2020.F = 1:27,
                             
                             run = paste0("run.", 1:27)
                             )

for(i.d in 1:length(unique(no.net$run))){
  slice <- no.net %>% 
    dplyr::filter(run == unique(no.net$run)[i.d])

  summary.output$F.ref.1990.ts[i.d] <- slice[min(which(slice$F.ref.1990 >= crit.F * max(slice$F.ref.1990))),]$time.step
  summary.output$F.ref.2000.ts[i.d] <- slice[min(which(slice$F.ref.2000 >= crit.F * max(slice$F.ref.2000))),]$time.step
  summary.output$F.ref.2010.ts[i.d] <- slice[min(which(slice$F.ref.2010 >= crit.F * max(slice$F.ref.2010))),]$time.step
  summary.output$F.ref.2020.ts[i.d] <- slice[min(which(slice$F.ref.2020 >= crit.F * max(slice$F.ref.2020))),]$time.step

  summary.output$F.ref.1990.F[i.d] <- crit.F * max(slice$F.ref.1990)
  summary.output$F.ref.2000.F[i.d] <- crit.F * max(slice$F.ref.2000)
  summary.output$F.ref.2010.F[i.d] <- crit.F * max(slice$F.ref.2010)
  summary.output$F.ref.2020.F[i.d] <- crit.F * max(slice$F.ref.2020)

  summary.output$run[i.d] <- unique(no.net$run)[i.d]
}

no.net.no.water <- summary.output$F.ref.2020.F
no.net.no.water.summary <- summary.output


plot(x = mean(summary.output$F.ref.1990.ts),
       y = mean(summary.output$F.ref.1990.F),
       col = "#332288",
       pch = 19,
       lwd = 2,
     ylim = c(0,.8),
     xlim = c(0,8),
     main = "without network, without waterways",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1990.ts) - sd(summary.output$F.ref.1990.ts),
            mean(summary.output$F.ref.1990.ts) + sd(summary.output$F.ref.1990.ts)),
      y = c(mean(summary.output$F.ref.1990.F), mean(summary.output$F.ref.1990.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1990.F) - sd(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.1990.F) + sd(summary.output$F.ref.1990.F)),
      x = c(mean(summary.output$F.ref.1990.ts), mean(summary.output$F.ref.1990.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1990.ts),
     y = mean(summary.output$F.ref.1990.F) + 0.05,
     label = "1990",
     col = "#332288")

points(x = mean(summary.output$F.ref.2000.ts),
       y = mean(summary.output$F.ref.2000.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2000.ts) - sd(summary.output$F.ref.2000.ts),
            mean(summary.output$F.ref.2000.ts) + sd(summary.output$F.ref.2000.ts)),
      y = c(mean(summary.output$F.ref.2000.F), mean(summary.output$F.ref.2000.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2000.F) - sd(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2000.F) + sd(summary.output$F.ref.2000.F)),
      x = c(mean(summary.output$F.ref.2000.ts), mean(summary.output$F.ref.2000.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2000.ts)+.5,
       y = mean(summary.output$F.ref.2000.F) - 0.05,
       col = "#44AA99",
       label = "2000")

points(x = mean(summary.output$F.ref.2010.ts),
       y = mean(summary.output$F.ref.2010.F),
       col = "#CC6677",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2010.ts) - sd(summary.output$F.ref.2010.ts),
            mean(summary.output$F.ref.2010.ts) + sd(summary.output$F.ref.2010.ts)),
      y = c(mean(summary.output$F.ref.2010.F), mean(summary.output$F.ref.2010.F)),
      col = "#CC6677",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2010.F) - sd(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2010.F) + sd(summary.output$F.ref.2010.F)),
      x = c(mean(summary.output$F.ref.2010.ts), mean(summary.output$F.ref.2010.ts)),
      col = "#CC6677",
      lwd = 2)
text(x = mean(summary.output$F.ref.2010.ts) - .5,
       y = mean(summary.output$F.ref.2010.F) + 0.05,
       col = "#CC6677",
       label = "2010")

points(x = mean(summary.output$F.ref.2020.ts),
       y = mean(summary.output$F.ref.2020.F),
       col = "#DDCC77",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2020.ts) - sd(summary.output$F.ref.2020.ts),
            mean(summary.output$F.ref.2020.ts) + sd(summary.output$F.ref.2020.ts)),
      y = c(mean(summary.output$F.ref.2020.F), mean(summary.output$F.ref.2020.F)),
      col = "#DDCC77",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2020.F) - sd(summary.output$F.ref.2020.F),
            mean(summary.output$F.ref.2020.F) + sd(summary.output$F.ref.2020.F)),
      x = c(mean(summary.output$F.ref.2020.ts), mean(summary.output$F.ref.2020.ts)),
      col = "#DDCC77",
      lwd = 2)
text(x = mean(summary.output$F.ref.2020.ts),
       y = mean(summary.output$F.ref.2020.F) + 0.05,
       col = "#DDCC77",
       label = "2020")

lines(x = c(
            x = mean(summary.output$F.ref.1990.ts),
            x = mean(summary.output$F.ref.2000.ts),
            x = mean(summary.output$F.ref.2010.ts),
            x = mean(summary.output$F.ref.2020.ts)
            ),
      y = c(
            mean(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2020.F)),
      lty = 3
      )

# no network but water ====
no.net <- all.data %>% dplyr::filter(net.spread == FALSE & water == "yes")

for(n.r in 1:(nrow(no.net)/time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), time.steps))
  } else {
    x <- paste(rep(paste0("run.", n.r), time.steps))
    r.id <- c(r.id, x)
  }
}
no.net$run <- r.id

summary.output <- data.frame(F.ref.1990.ts = 1:27,
                             F.ref.2000.ts = 1:27,
                             F.ref.2010.ts = 1:27,
                             F.ref.2020.ts = 1:27,
                             
                             F.ref.1990.F = 1:27,
                             F.ref.2000.F = 1:27,
                             F.ref.2010.F = 1:27,
                             F.ref.2020.F = 1:27,
                             
                             run = paste0("run.", 1:27)
)

for(i.d in 1:length(unique(no.net$run))){
  slice <- no.net %>% 
    dplyr::filter(run == unique(no.net$run)[i.d])
  
  summary.output$F.ref.1990.ts[i.d] <- slice[min(which(slice$F.ref.1990 >= crit.F * max(slice$F.ref.1990))),]$time.step
  summary.output$F.ref.2000.ts[i.d] <- slice[min(which(slice$F.ref.2000 >= crit.F * max(slice$F.ref.2000))),]$time.step
  summary.output$F.ref.2010.ts[i.d] <- slice[min(which(slice$F.ref.2010 >= crit.F * max(slice$F.ref.2010))),]$time.step
  summary.output$F.ref.2020.ts[i.d] <- slice[min(which(slice$F.ref.2020 >= crit.F * max(slice$F.ref.2020))),]$time.step
  
  summary.output$F.ref.1990.F[i.d] <- crit.F * max(slice$F.ref.1990)
  summary.output$F.ref.2000.F[i.d] <- crit.F * max(slice$F.ref.2000)
  summary.output$F.ref.2010.F[i.d] <- crit.F * max(slice$F.ref.2010)
  summary.output$F.ref.2020.F[i.d] <- crit.F * max(slice$F.ref.2020)
  
  summary.output$run[i.d] <- unique(no.net$run)[i.d]
}

no.net.but.water <- summary.output$F.ref.2020.F
no.net.but.water.summary <- summary.output

plot(x = mean(summary.output$F.ref.1990.ts),
     y = mean(summary.output$F.ref.1990.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.8),
     xlim = c(0,8),
     main = "without network, with waterways",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1990.ts) - sd(summary.output$F.ref.1990.ts),
            mean(summary.output$F.ref.1990.ts) + sd(summary.output$F.ref.1990.ts)),
      y = c(mean(summary.output$F.ref.1990.F), mean(summary.output$F.ref.1990.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1990.F) - sd(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.1990.F) + sd(summary.output$F.ref.1990.F)),
      x = c(mean(summary.output$F.ref.1990.ts), mean(summary.output$F.ref.1990.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1990.ts),
     y = mean(summary.output$F.ref.1990.F) + 0.05,
     label = "1990",
     col = "#332288")

points(x = mean(summary.output$F.ref.2000.ts),
       y = mean(summary.output$F.ref.2000.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2000.ts) - sd(summary.output$F.ref.2000.ts),
            mean(summary.output$F.ref.2000.ts) + sd(summary.output$F.ref.2000.ts)),
      y = c(mean(summary.output$F.ref.2000.F), mean(summary.output$F.ref.2000.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2000.F) - sd(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2000.F) + sd(summary.output$F.ref.2000.F)),
      x = c(mean(summary.output$F.ref.2000.ts), mean(summary.output$F.ref.2000.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2000.ts)+.5,
     y = mean(summary.output$F.ref.2000.F) - 0.05,
     col = "#44AA99",
     label = "2000")

points(x = mean(summary.output$F.ref.2010.ts),
       y = mean(summary.output$F.ref.2010.F),
       col = "#CC6677",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2010.ts) - sd(summary.output$F.ref.2010.ts),
            mean(summary.output$F.ref.2010.ts) + sd(summary.output$F.ref.2010.ts)),
      y = c(mean(summary.output$F.ref.2010.F), mean(summary.output$F.ref.2010.F)),
      col = "#CC6677",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2010.F) - sd(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2010.F) + sd(summary.output$F.ref.2010.F)),
      x = c(mean(summary.output$F.ref.2010.ts), mean(summary.output$F.ref.2010.ts)),
      col = "#CC6677",
      lwd = 2)
text(x = mean(summary.output$F.ref.2010.ts) - .5,
     y = mean(summary.output$F.ref.2010.F) + 0.05,
     col = "#CC6677",
     label = "2010")

points(x = mean(summary.output$F.ref.2020.ts),
       y = mean(summary.output$F.ref.2020.F),
       col = "#DDCC77",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2020.ts) - sd(summary.output$F.ref.2020.ts),
            mean(summary.output$F.ref.2020.ts) + sd(summary.output$F.ref.2020.ts)),
      y = c(mean(summary.output$F.ref.2020.F), mean(summary.output$F.ref.2020.F)),
      col = "#DDCC77",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2020.F) - sd(summary.output$F.ref.2020.F),
            mean(summary.output$F.ref.2020.F) + sd(summary.output$F.ref.2020.F)),
      x = c(mean(summary.output$F.ref.2020.ts), mean(summary.output$F.ref.2020.ts)),
      col = "#DDCC77",
      lwd = 2)
text(x = mean(summary.output$F.ref.2020.ts),
     y = mean(summary.output$F.ref.2020.F) + 0.05,
     col = "#DDCC77",
     label = "2020")

lines(x = c(
  x = mean(summary.output$F.ref.1990.ts),
  x = mean(summary.output$F.ref.2000.ts),
  x = mean(summary.output$F.ref.2010.ts),
  x = mean(summary.output$F.ref.2020.ts)
),
y = c(
  mean(summary.output$F.ref.1990.F),
  mean(summary.output$F.ref.2000.F),
  mean(summary.output$F.ref.2010.F),
  mean(summary.output$F.ref.2020.F)),
lty = 3
)


# network and water ====
net <- all.data %>% dplyr::filter(net.spread == TRUE &water == "yes")

for(n.r in 1:(nrow(net)/time.steps)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), 15))
  } else {
    x <- paste(rep(paste0("run.", n.r), 15))
    r.id <- c(r.id, x)
  }
}
net$run <- r.id

summary.output <- data.frame(
                             F.ref.1990.ts = 1:(nrow(net)/15),
                             F.ref.2000.ts = 1:(nrow(net)/15),
                             F.ref.2010.ts = 1:(nrow(net)/15),
                             F.ref.2020.ts = 1:(nrow(net)/15),

                             F.ref.1990.F = 1:(nrow(net)/15),
                             F.ref.2000.F = 1:(nrow(net)/15),
                             F.ref.2010.F = 1:(nrow(net)/15),
                             F.ref.2020.F = 1:(nrow(net)/15),

                             run = paste0("run.", 1:(nrow(net)/15))
)

for(i.d in 1:length(unique(net$run))){
  slice <- net %>% 
    dplyr::filter(run == unique(net$run)[i.d])

  summary.output$F.ref.1990.ts[i.d] <- slice[min(which(slice$F.ref.1990 >= crit.F * max(slice$F.ref.1990))),]$time.step
  summary.output$F.ref.2000.ts[i.d] <- slice[min(which(slice$F.ref.2000 >= crit.F * max(slice$F.ref.2000))),]$time.step
  summary.output$F.ref.2010.ts[i.d] <- slice[min(which(slice$F.ref.2010 >= crit.F * max(slice$F.ref.2010))),]$time.step
  summary.output$F.ref.2020.ts[i.d] <- slice[min(which(slice$F.ref.2020 >= crit.F * max(slice$F.ref.2020))),]$time.step

  

  summary.output$F.ref.1990.F[i.d] <- crit.F * max(slice$F.ref.1990)
  summary.output$F.ref.2000.F[i.d] <- crit.F * max(slice$F.ref.2000)
  summary.output$F.ref.2010.F[i.d] <- crit.F * max(slice$F.ref.2010)
  summary.output$F.ref.2020.F[i.d] <- crit.F * max(slice$F.ref.2020)

  
  summary.output$run[i.d] <- unique(net$run)[i.d]
}

net.and.water <- summary.output$F.ref.2020.F
net.and.water.summary <- summary.output


plot(x = mean(summary.output$F.ref.1980.ts),
     y = mean(summary.output$F.ref.1980.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.8),
     xlim = c(0,8),
     main = "with network and water",
     ylab = "F-score",
     xlab = "time.step")
lines(x = c(mean(summary.output$F.ref.1980.ts) - sd(summary.output$F.ref.1980.ts),
            mean(summary.output$F.ref.1980.ts) + sd(summary.output$F.ref.1980.ts)),
      y = c(mean(summary.output$F.ref.1980.F), mean(summary.output$F.ref.1980.F)),
      col = "#332288",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1980.F) - sd(summary.output$F.ref.1980.F),
            mean(summary.output$F.ref.1980.F) + sd(summary.output$F.ref.1980.F)),
      x = c(mean(summary.output$F.ref.1980.ts), mean(summary.output$F.ref.1980.ts)),
      col = "#332288",
      lwd = 2)
text(x = mean(summary.output$F.ref.1980.ts),
     y = mean(summary.output$F.ref.1980.F) + 0.05,
     label = "1980",
     col = "#332288")

points(x = mean(summary.output$F.ref.1990.ts),
       y = mean(summary.output$F.ref.1990.F),
       col = "#117733",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.1990.ts) - sd(summary.output$F.ref.1990.ts),
            mean(summary.output$F.ref.1990.ts) + sd(summary.output$F.ref.1990.ts)),
      y = c(mean(summary.output$F.ref.1990.F), mean(summary.output$F.ref.1990.F)),
      col = "#117733",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.1990.F) - sd(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.1990.F) + sd(summary.output$F.ref.1990.F)),
      x = c(mean(summary.output$F.ref.1990.ts), mean(summary.output$F.ref.1990.ts)),
      col = "#117733",
      lwd = 2)
text(x = mean(summary.output$F.ref.1990.ts)-.5,
     y = mean(summary.output$F.ref.1990.F) - 0.05,
     col = "#117733",
     label = "1990")

points(x = mean(summary.output$F.ref.2000.ts),
       y = mean(summary.output$F.ref.2000.F),
       col = "#44AA99",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2000.ts) - sd(summary.output$F.ref.2000.ts),
            mean(summary.output$F.ref.2000.ts) + sd(summary.output$F.ref.2000.ts)),
      y = c(mean(summary.output$F.ref.2000.F), mean(summary.output$F.ref.2000.F)),
      col = "#44AA99",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2000.F) - sd(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2000.F) + sd(summary.output$F.ref.2000.F)),
      x = c(mean(summary.output$F.ref.2000.ts), mean(summary.output$F.ref.2000.ts)),
      col = "#44AA99",
      lwd = 2)
text(x = mean(summary.output$F.ref.2000.ts)+.5,
     y = mean(summary.output$F.ref.2000.F) - 0.05,
     col = "#44AA99",
     label = "2000")


points(x = mean(summary.output$F.ref.2010.ts),
       y = mean(summary.output$F.ref.2010.F),
       col = "#88CCEE",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2010.ts) - sd(summary.output$F.ref.2010.ts),
            mean(summary.output$F.ref.2010.ts) + sd(summary.output$F.ref.2010.ts)),
      y = c(mean(summary.output$F.ref.2010.F), mean(summary.output$F.ref.2010.F)),
      col = "#88CCEE",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2010.F) - sd(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2010.F) + sd(summary.output$F.ref.2010.F)),
      x = c(mean(summary.output$F.ref.2010.ts), mean(summary.output$F.ref.2010.ts)),
      col = "#88CCEE",
      lwd = 2)
text(x = mean(summary.output$F.ref.2010.ts) - .5,
     y = mean(summary.output$F.ref.2010.F) + 0.05,
     col = "#88CCEE",
     label = "2010")

points(x = mean(summary.output$F.ref.2020.ts),
       y = mean(summary.output$F.ref.2020.F),
       col = "#DDCC77",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2020.ts) - sd(summary.output$F.ref.2020.ts),
            mean(summary.output$F.ref.2020.ts) + sd(summary.output$F.ref.2020.ts)),
      y = c(mean(summary.output$F.ref.2020.F), mean(summary.output$F.ref.2020.F)),
      col = "#DDCC77",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2020.F) - sd(summary.output$F.ref.2020.F),
            mean(summary.output$F.ref.2020.F) + sd(summary.output$F.ref.2020.F)),
      x = c(mean(summary.output$F.ref.2020.ts), mean(summary.output$F.ref.2020.ts)),
      col = "#DDCC77",
      lwd = 2)
text(x = mean(summary.output$F.ref.2020.ts),
     y = mean(summary.output$F.ref.2020.F) + 0.05,
     col = "#DDCC77",
     label = "2020")


lines(x = c(
            x = mean(summary.output$F.ref.1990.ts),
            x = mean(summary.output$F.ref.2000.ts),
            x = mean(summary.output$F.ref.2010.ts),
            x = mean(summary.output$F.ref.2020.ts)
            ),
      y = c(
            mean(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2020.F)
            ),
      lty = 3
)


# t.test and boxplot for performance analysis ====


no.net.no.water.summary$network <- FALSE
no.net.no.water.summary$water <- FALSE
no.net.no.water.summary$group <- "no.net.no.water"

no.net.but.water.summary$network <- FALSE
no.net.but.water.summary$water <- TRUE
no.net.but.water.summary$group <- "no.net.but.water"

net.and.water.summary$network <- TRUE
net.and.water.summary$water <- TRUE
net.and.water.summary$group <- "net.and.water"

performance.data <- rbind(no.net.no.water.summary,
                          no.net.but.water.summary,
                          
                          net.and.water.summary)


par(mfrow = c(1,1))
boxplot(F.ref.2020.F ~ group,
        performance.data,
        ylim = c(0,.8))

mod <- lm(F.ref.2020.F ~ group,
          performance.data)

resid <- residuals(mod)
shapiro.test(resid)

car::leveneTest(F.ref.2020.F ~ group, 
                data = performance.data, 
                center = median) 

oneway.test(F.ref.2020.F ~ group,
            performance.data,
            var.equal = FALSE)

rstatix::games_howell_test(F.ref.2020.F ~ group, data = performance.data)
