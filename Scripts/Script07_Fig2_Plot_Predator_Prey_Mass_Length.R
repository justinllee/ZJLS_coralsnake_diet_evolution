### Script objectives:
### This script executes a Phylogenetic Generalized Linear Mixed Model 
### to analyze the relationship between predator length and prey length
### in the coralsnake diet dataset

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Import datasets
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data.csv')

##
dt <- coral[!is.na(coral$predator_mass) & !is.na(coral$prey_mass), ]
dt <- dt[,c("predator", "predator_mass", "prey_mass")]
dt$log_pred <- log(dt$predator_mass, 2)
dt$log_prey <- log(dt$prey_mass, 2)
dt$rpm <- dt$prey_mass / dt$predator_mass

##
dl <- coral[!is.na(coral$predator_svl) & !is.na(coral$prey_tl), ]
dl <- dl[,c("predator", "predator_svl", "prey_tl")]
dl <- dl[dl$prey_tl != "", ]
dl$prey_tl <- as.numeric(dl$prey_tl)
dl$log_pred <- log(dl$predator_svl, 2)
dl$log_prey <- log(dl$prey_tl, 2)
dl$rpl <- dl$prey_tl / dl$predator_svl

## Figure 2: Predator-prey mass and length
plot.new()
pdf(file = "Figure2_Part1_RPM_and_RPL.pdf", width = 7.5, height = 5)
par(mfrow = c(2,2), mar = c(3,3,1,3) - 0.4, #c(3,3,1,3)
    oma = c(1,1,0,0), mgp = c(1.6,0.6,0), 
    cex.axis = 0.75, cex.lab = 0.75)
hist(dt$rpm, breaks = 25, xlim = c(0,1.0), col = 'indianred1', cex = 0.8, 
     ylab = "Frequency", xlab = "Relative Prey Mass", main = NA, las = 1)
mtext("A", side=3, line=-1.25, cex=1.5, las = 1, adj = -0.2)
plot(dt$log_pred, dt$log_prey, 
     xlab="Log Predator Mass",
     ylab="Log Prey Mass", pch = 24,
     cex.axis = 0.75, frame = T,
     las = 1, mgp = c(1.25,0.55,0),
     col = "#8B345C")
mtext("B", side=3, line=-1.4, cex=1.5, las = 1, adj = -0.2)
hist(dl$rpl, breaks = 25, xlim = c(0,1.2), ylim = c(0,25), cex = 0.8, col = 'antiquewhite', main = NA, 
     xlab = "Relative Prey Size", las = 1)
mtext("C", side=3, line=-1.25, cex=1.5, las = 1, adj = -0.2)
plot(dl$log_pred, dl$log_prey, 
     xlab="Log Predator Length",
     ylab="Log Prey Length", pch = 25,
     cex.axis = 0.75, frame = T,
     las = 1, mgp = c(1.4,0.55,0),
     col = "#1F8C8A")
mtext("D", side=3, line=-1.25, cex=1.5, las = 1, adj = -0.2)
dev.off()

## End script