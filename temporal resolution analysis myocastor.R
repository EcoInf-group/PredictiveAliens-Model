library(dplyr)

no.net.no.water <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.no.waterways.continued.csv")
no.net.water <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.FALSE.csv")
net <- read.csv("data/simulation output/myocastor coypus/30.11.2026.parameter estimation.net.spread.TRUE.csv")

no.net.no.water$water <- "no"
no.net.water$water <- "yes"

all.data <- rbind(no.net.no.water,
                  no.net.water)

boxplot(F.ref.2020 ~ net.spread,
        data = all.data,
        ylab = "F1 (year 2020)",
        main = "Model performance for M. coypus")

crit.F <- .975
time.steps <- 15

par(mfrow = c(1,2))

# network not allowed ====
no.net <- all.data %>% dplyr::filter(water == "no")

for(n.r in 1:27) {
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

no.net.performance <- summary.output$F.ref.2025.F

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

# network allowed ====
for(n.r in 1:(nrow(net)/15)) {
  if(n.r == 1){
    r.id <- paste(rep(paste0("run.", n.r), 15))
  } else {
    x <- paste(rep(paste0("run.", n.r), 15))
    r.id <- c(r.id, x)
  }
}
net$run <- r.id

summary.output <- data.frame(F.ref.1980.ts = 1:(nrow(net)/15),
                             F.ref.1990.ts = 1:(nrow(net)/15),
                             F.ref.2000.ts = 1:(nrow(net)/15),
                             F.ref.2010.ts = 1:(nrow(net)/15),
                             F.ref.2020.ts = 1:(nrow(net)/15),
                             F.ref.2025.ts = 1:(nrow(net)/15),
                             
                             F.ref.1980.F = 1:(nrow(net)/15),
                             F.ref.1990.F = 1:(nrow(net)/15),
                             F.ref.2000.F = 1:(nrow(net)/15),
                             F.ref.2010.F = 1:(nrow(net)/15),
                             F.ref.2020.F = 1:(nrow(net)/15),
                             F.ref.2025.F = 1:(nrow(net)/15),
                             
                             run = paste0("run.", 1:(nrow(net)/15))
)

for(i.d in 1:length(unique(net$run))){
  slice <- net %>% 
    dplyr::filter(run == unique(net$run)[i.d])
  summary.output$F.ref.1980.ts[i.d] <- slice[min(which(slice$F.ref.ini.1980 >= crit.F * max(slice$F.ref.ini.1980))),]$time.step
  summary.output$F.ref.1990.ts[i.d] <- slice[min(which(slice$F.ref.1990 >= crit.F * max(slice$F.ref.1990))),]$time.step
  summary.output$F.ref.2000.ts[i.d] <- slice[min(which(slice$F.ref.2000 >= crit.F * max(slice$F.ref.2000))),]$time.step
  summary.output$F.ref.2010.ts[i.d] <- slice[min(which(slice$F.ref.2010 >= crit.F * max(slice$F.ref.2010))),]$time.step
  summary.output$F.ref.2020.ts[i.d] <- slice[min(which(slice$F.ref.2020 >= crit.F * max(slice$F.ref.2020))),]$time.step
  summary.output$F.ref.2025.ts[i.d] <- slice[min(which(slice$F.ref.2025 >= crit.F * max(slice$F.ref.2025))),]$time.step
  
  summary.output$F.ref.1980.F[i.d] <- crit.F * max(slice$F.ref.ini.1980)
  summary.output$F.ref.1990.F[i.d] <- crit.F * max(slice$F.ref.1990)
  summary.output$F.ref.2000.F[i.d] <- crit.F * max(slice$F.ref.2000)
  summary.output$F.ref.2010.F[i.d] <- crit.F * max(slice$F.ref.2010)
  summary.output$F.ref.2020.F[i.d] <- crit.F * max(slice$F.ref.2020)
  summary.output$F.ref.2025.F[i.d] <- crit.F * max(slice$F.ref.2025)
  
  summary.output$run[i.d] <- unique(net$run)[i.d]
}

net.performance <- summary.output$F.ref.2025.F

plot(x = mean(summary.output$F.ref.1980.ts),
     y = mean(summary.output$F.ref.1980.F),
     col = "#332288",
     pch = 19,
     lwd = 2,
     ylim = c(0,.8),
     xlim = c(0,8),
     main = "with network",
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


points(x = mean(summary.output$F.ref.2025.ts),
       y = mean(summary.output$F.ref.2025.F),
       col = "#CC6677",
       pch = 19,
       lwd = 2)
lines(x = c(mean(summary.output$F.ref.2025.ts) - sd(summary.output$F.ref.2025.ts),
            mean(summary.output$F.ref.2025.ts) + sd(summary.output$F.ref.2025.ts)),
      y = c(mean(summary.output$F.ref.2025.F), mean(summary.output$F.ref.2025.F)),
      col = "#CC6677",
      lwd = 2)
lines(y = c(mean(summary.output$F.ref.2025.F) - sd(summary.output$F.ref.2025.F),
            mean(summary.output$F.ref.2025.F) + sd(summary.output$F.ref.2025.F)),
      x = c(mean(summary.output$F.ref.2025.ts), mean(summary.output$F.ref.2025.ts)),
      col = "#CC6677",
      lwd = 2)
text(x = mean(summary.output$F.ref.2025.ts) + .5,
     y = mean(summary.output$F.ref.2025.F) - 0.05,
     col = "#CC6677",
     label = "2025")

lines(x = c(x = mean(summary.output$F.ref.1980.ts),
            x = mean(summary.output$F.ref.1990.ts),
            x = mean(summary.output$F.ref.2000.ts),
            x = mean(summary.output$F.ref.2010.ts),
            x = mean(summary.output$F.ref.2020.ts),
            x = mean(summary.output$F.ref.2025.ts)),
      y = c(mean(summary.output$F.ref.1980.F),
            mean(summary.output$F.ref.1990.F),
            mean(summary.output$F.ref.2000.F),
            mean(summary.output$F.ref.2010.F),
            mean(summary.output$F.ref.2020.F),
            mean(summary.output$F.ref.2025.F)),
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

