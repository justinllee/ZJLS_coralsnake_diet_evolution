### Script objectives:
### This script executes a Phylogenetic Generalized Linear Mixed Model 
### to analyze the relationship between predator length and prey length
### in the coralsnake diet dataset

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare Packages: install.packages(c("MCMCglmm","ape","coda"))
library(MCMCglmm)
library(ape)
library(coda)
library(phytools)
library(dplyr)
library(tidyr)

## Import datasets
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data_JLL_R1.csv')
dt <- coral[!is.na(coral$predator_svl) & !is.na(coral$prey_tl), ]
dt <- dt[,c("predator", "predator_svl", "prey_tl")]
dt <- dt[dt$prey_tl != "", ]
dt$prey_tl <- as.numeric(dt$prey_tl)
agg <- read.csv('Master datasets/aggregate_taxa_R1.csv')
tree <- ape::read.tree('Micrurus_appended_tree_R1.tre')

## Aggregate taxa in dataset
colnames(agg)[1] <- "species"
agg$species <- chartr(" ", "_", agg$species)
agg$group <- chartr(" ", "_", agg$group)
index <- match(dt$predator, agg$species)
dt$predator <- agg$group[index]

## Remove species not in tree
dt <- dt[dt$predator %in% tree$tip.label,]
corals <- unique(dt$predator)
phy <- ape::keep.tip(tree, corals)
dt$animal <- dt$predator
dt$predator <- as.factor(dt$predator)

## Error dialog
if(!all(dt$animal %in% tree$tip.label)){
  stop("an error occurred")
}

## Build phylogenetic inverse matrix
inv_phylo <- inverseA(phy, nodes = "TIPS", scale = TRUE)$Ainv

## Log-transform lengths:
dt$log_pred <- log(dt$predator_svl, 2)
dt$log_prey <- log(dt$prey_tl, 2)

## Build priors for phylogenetic model
prior_slope <- list(
  G = list(
    G1 = list(V = 1, nu = 0.002),  # phylogenetic effect
    G2 = list(V = 1, nu = 0.002)   # random slope
  ),
  R = list(V = 1, nu = 0.002)
)

## Perform three chains of model to test for convergence
n_chains= 3
m_list <- list()
for(cc in 1:n_chains){
  m_list[[cc]] = MCMCglmm(
    log_prey ~ log_pred, #Fixed effect: a population-level slope of log_pred
    random = ~ predator:log_pred + animal,  #Random slope
    ginverse = list(animal = inv_phylo), #Phylogenetic random intercept
    data = dt,
    family = "gaussian",
    prior = prior_slope,
    nitt = 20000, burnin = 5000, thin = 10,
    pr = TRUE,
  )
}

## Check if MCMC runs were sufficient using trace plots
model = m_list[[1]]
plot(model$Sol) # fixed effects traces
plot(model$VCV) # random effects traces

## Check effective sample sizes
mean(effectiveSize(model$Sol)>200)
names(effectiveSize(model$Sol))[effectiveSize(model$Sol)<=200]

## Check Heidelberger–Welch diagnostics
heidel.diag(model$Sol)
heidel.diag(model$VCV)

## Combine all three MCMC chains
chains_fixef <- mcmc.list(
  mcmc(m_list[[1]]$Sol),
  mcmc(m_list[[2]]$Sol),
  mcmc(m_list[[3]]$Sol)
)

chains_vcv <- mcmc.list(
  mcmc(m_list[[1]]$VCV),
  mcmc(m_list[[2]]$VCV),
  mcmc(m_list[[3]]$VCV)
)

## Check convergence with Gelman-Rubin diagnostics, PSRF < 1.1
gelman.diag(chains_fixef)
gelman.diag(chains_vcv)

## Check for phylogenetic signal using Pagel's Lambda-like metrics
vcv <- rbind(
  m_list[[1]]$VCV,
  m_list[[2]]$VCV,
  m_list[[3]]$VCV
)

lambda_post <- vcv[, "animal"] / (vcv[, "animal"] + vcv[, "units"])
mean(lambda_post)
quantile(lambda_post, c(0.025, 0.5, 0.975))

## Calculate Bayesian R-squared or variance partitioning
var_total <- rowSums(vcv)
r2_phylo <- mean(vcv[,"animal"] / var_total)
r2_slope <- mean(vcv[,"predator:log_pred"] / var_total)
r2_resid <- mean(vcv[,"units"] / var_total)
r2_phylo # if large, strong phylogenetic signal
r2_slope # if large, strong variation among species
r2_resid # if large, model is not capturing a lot of variation

## Statistical support of model
summary(model)
summary(model)$solutions
summary(model)$Gcovariances
summary(model)$Rcovariances
summary(vcv)

## Plot predictive model fit
m3 = m_list[[3]] # pick one of the 3 chains 
y_pred <- posterior.mode(m3$Sol[, "(Intercept)"]) +
  posterior.mode(m3$Sol[, "log_pred"]) * dt$log_pred

quartz(width = 5, height = 3.5)
par(mar = c(3,3,1,1),
    oma = c(1,1,1,1))
plot(dt$log_pred, dt$log_prey, 
     xlab="Log Predator Length",
     ylab="Log Prey Length", pch = 24,
     cex.axis = 1, frame = T,
     las = 1, mgp = c(2,0.6,0))
points(dt$log_pred, y_pred, col = "red", pch = 16) #predictor
dev.off()

## Get posterior means for fixed effects
mod = m_list[[3]]
fixef_mean <- colMeans(mod$Sol[, "log_pred", drop = FALSE])
intercept_mean <- mean(mod$Sol[, "(Intercept)"])

## Extract random slopes and intercepts for species
intercept_spp <- apply(mod$Sol[,grep("animal.", colnames(mod$Sol))], 2, mean)
species_intercepts <- intercept_mean + intercept_spp
names(species_intercepts) = sub("animal.", "", names(species_intercepts))

## Get slope columns
species_slope_cols <- grep("predator:log_pred", colnames(mod$Sol), value = TRUE)

## Extract species names by removing numeric suffix
species_names_clean <- gsub("predator:log_pred\\.|\\.[0-9]+$", "", 
                            species_slope_cols)
species_names_clean = sub("\\..*$", "", species_names_clean)

## Compute posterior mean slope per species, aggregating duplicates
species_slopes <- tapply(
  colMeans(mod$Sol[, species_slope_cols]),   # mean slope for each column
  species_names_clean,                       # group by clean species name
  mean                                       # take mean across duplicates
)

## Figure 2B: Plot prey and predator lengths with just one color
plot(dt$log_pred, dt$log_prey, 
     xlab="Log Predator Length",
     ylab="Log Prey Length", pch = 24,
     cex.axis = 1, frame = T,
     las = 1, mgp = c(2,0.6,0),
     col = "#1F8C8A")

## Plot intercepts and slopes in a phylogeny:
quartz(width = 7.5, height = 5)
par(mfrow=c(1,2), mar = c(2,2,1,1))
cols <- colorRampPalette(c("blue", "yellow", "red"))(100) #Intercepts
tip_colors <- cols[as.numeric(cut(species_intercepts, breaks=100))]
plot(phy, tip.color = tip_colors, cex =0.7, label.offset = 1.0)
tiplabels(pch = 21, bg = tip_colors, cex = 0.75)
axisPhylo()
title("Intercepts")
cols <- colorRampPalette(c("blue", "yellow", "red"))(100) #Slopes
tip_colors <- cols[as.numeric(cut(species_slopes, breaks=100))]
plot(phy, tip.color = tip_colors, cex =0.7, label.offset = 1.0)
tiplabels(pch = 21, bg = tip_colors, cex = 0.75)
axisPhylo()
title("Slopes")
dev.off()

## Plot prey and predator lengths colored by species 
subclade_spp = phy$tip.label[getDescendants(phy, 28)]
est2plot = as.data.frame(cbind(species_intercepts, species_slopes))
est2plot$subclade = rownames(est2plot) %in% subclade_spp

spp_xranges = aggregate(dt$log_pred, by=list(dt$predator), range)
spp_yranges = aggregate(dt$log_prey, by=list(dt$predator), range)

limits = cbind(spp_xranges$x, spp_yranges$x)
colnames(limits) = c("xmin", "xmax", "ymin", "ymax")
rownames(limits) = spp_xranges$Group.1
limits = limits[match(rownames(est2plot), rownames(limits)),]

est2plot = cbind(est2plot, limits)
est2plot$col = c(
  "#A40000", "#7D0D22", "#561A44", "#2F2866", "#143875", "#0D4D60",
  "#08624B", "#017736", "#2E8C29", "#73A121", "#B9B719", "#777100", 
  "#FFCD12", "#974400", "#5e880f", "#EBAF34", "#D89157", "#C4737A", 
  "#B1598A", "#9E4673", "#8B345C", "#782145", "#5D3751", "#3E616D", 
  "#1F8C8A", "#00B7A7", "#1AAA79", "#ACFA70")

plot(NA, xlim=range(dt$log_pred),
     ylim=range(dt$log_prey),
     xlab="Log Predator Length",
     ylab="Log Prey Length",
     cex.axis = 1, frame = T,
     las = 1, mgp = c(2,0.6,0)
)
i=1
for(i in 1:nrow(est2plot)){
  aux = dt[dt$predator %in% rownames(est2plot)[i],]
  
  pt_i = ifelse(est2plot$subclade[i], 1,2)
  
  points(x = aux$log_pred, y=aux$log_prey, 
         col=est2plot$col[i], pch=24)
}

## End script
