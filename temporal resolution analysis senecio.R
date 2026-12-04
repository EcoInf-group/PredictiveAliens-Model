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

par(mfrow = c(1,2))
plot(F.ref.2009 ~ time.step, 
     all.data,
     ylim = c(0,0.7),
     xlim = c(0, n.time.steps))

# net <- all.data %>% 
#   dplyr::filter(net.spread == TRUE)
# no.net <- all.data %>% 
#   dplyr::filter(net.spread == FALSE)

# x11(title = "net")
# plot(net)
# x11(title = "no.net")
# plot(no.net)

# performance::check_model(glm(F.ref.2009 ~ as.factor(min.tr.quantile), data = net, Gamma))
# performance::check_model(glm(F.ref.2009 ~ as.factor(max.dist.quantile), data = net))

# kruskal.test(F.ref.2009 ~ as.factor(min.tr.quantile), data = net)
# FSA::dunnTest(F.ref.2009 ~ as.factor(min.tr.quantile), data = net, "holm")
# kruskal.test(F.ref.2009 ~ as.factor(max.dist.quantile), data = net)
# FSA::dunnTest(F.ref.2009 ~ as.factor(max.dist.quantile), data = net, "holm")
# 
# library(ggplot2)
# ggplot(net, aes(x = as.factor(min.tr.quantile), y = F.ref.2009, fill = as.factor(min.tr.quantile))) +
#   geom_boxplot(alpha = 0.7) +
#   geom_jitter(width = 0.2, alpha = 0.5) + # Zeigt die einzelnen Datenpunkte
#   theme_minimal() +
#   labs(title = "Verteilung der Response pro Gruppe",
#        subtitle = "Visualisierung der Gruppenunterschiede")
# 
# ggplot(net, aes(x = as.factor(max.dist.quantile), y = F.ref.2009, fill = as.factor(max.dist.quantile))) +
#   geom_boxplot(alpha = 0.7) +
#   geom_jitter(width = 0.2, alpha = 0.5) + # Zeigt die einzelnen Datenpunkte
#   theme_minimal() +
#   labs(title = "Verteilung der Response pro Gruppe",
#        subtitle = "Visualisierung der Gruppenunterschiede")

# plot(F.ref.2009 ~ time.step, 
#      data = no.net, 
#      ylim = c(0,0.7),
#      xlim = c(0,n.time.steps),
#      col = "green")
# points(F.ref.2009 ~ time.step, 
#        data = net, 
#        ylim = c(0,0.7),
#        xlim = c(0,n.time.steps),
#        col = "orange")


# network not allowed ====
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

no.net.performance <- summary.output$F.ref.2009.F
no.net.summary <- summary.output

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


# network allowed ====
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

net.performance <- summary.output$F.ref.2009.F
net.summary <- summary.output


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


# no difference in temporal patterns between network mode: ====
plot(F.ref.2009.ts ~ F.ref.1999.ts, no.net.summary, ylim = c(5,40), xlim = c(0,40), main = "no network")
plot(F.ref.2009.ts ~ F.ref.1999.ts, net.summary, ylim = c(5,40), xlim = c(0,40), main = "network")

plot(dec.2 ~ dec.1, no.net.summary, ylim = c(0,10), xlim = c(0,35), main = "no network")
plot(dec.2 ~ dec.1, net.summary, ylim = c(0,10), xlim = c(0,40), main = "network")


# t.test and boxplot for performance analysis ====
performance.data <- tibble(net.spread = c(rep(FALSE, length(no.net.performance)), 
                                          rep(TRUE, length(net.performance))),
                           F1 = c(no.net.performance,
                                  net.performance))

par(mfrow = c(1,1))
boxplot(F1 ~ net.spread,
        performance.data,
        ylim = c(0,.8))

shapiro.test(no.net.performance)
shapiro.test(net.performance)

car::leveneTest(F1 ~ net.spread,
                performance.data)

wilcox.test(F1 ~ net.spread,
            performance.data)
t.test(F1 ~ net.spread,
       performance.data,
       var.equal = FALSE)


kruskal.test(F.ref.2009.F ~ as.factor(min.tr.quantile), data = net.summary)

kruskal.test(F.ref.2009.F ~ as.factor(max.dist.quantile), data = net.summary)
FSA::dunnTest(F.ref.2009.F ~ as.factor(max.dist.quantile), data = net.summary, "holm")

library(ggplot2)
ggplot(net.summary, aes(x = as.factor(max.dist.quantile), y = F.ref.2009.F, fill = as.factor(max.dist.quantile))) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) + # Zeigt die einzelnen Datenpunkte
  theme_minimal() +
  labs(title = "Verteilung der Response pro Gruppe",
       subtitle = "Visualisierung der Gruppenunterschiede")

