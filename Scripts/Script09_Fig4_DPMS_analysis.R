### Script objectives:
### This script conducts the Dirichlet-Process Multinomial state model
### on the coralsnake diet dataset and plots those states on a modified
### phylogeny by Title et al. (2024).

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare packages
library(ape)
library(macroevolution)
library(RColorBrewer)
library(ggplot2)
library(tidyverse)
library(cowplot)
library(gridGraphics)

## Import datasets
tree <- ape::read.tree("Micrurus_appended_tree_R1.tre")
phy <- macroevolution::read.newick("Micrurus_appended_tree_R1.tre")
snakediet <- read.csv("bhc_dataset_Micrurus_R1.csv")

## Prepare analysis
ncat <- length(unique(snakediet$food))
x = xtabs(snakediet$count ~ snakediet$species + snakediet$food)

dir.create("Phylo_BHC_Micrurus_new") #creates a new folder output
setwd("./Phylo_BHC_Micrurus_new/")

## Start Markov Process Model
NSTATE = 1000
BETA=1
niter=10000 
thin=10

mcmc = macroevolution::make.rcm.dmm(phy, snakediet, NSTATE, beta.init=BETA)
output.file = "mcmc_1000_1.out"
mcmc(
  niter=niter,
  thin=thin,
  output.file=output.file) 

Exfile = "Enodestate_1000_1.rds"
resultfile = output.file

out = macroevolution::read.rcm.dmm(resultfile)
map = which.max(rowSums(out$pars[, 1:2]))
obj = make.rcm.dmm.from.sample(map, resultfile)

diet_states <- obj$tip.state
diet_props <- obj$dens.map

obj = macroevolution::make.rcm.dmm.from.sample(500, resultfile)

## Extract multinomial diet states
ntip = macroevolution::Ntip(phy)
nnode = macroevolution::Nnode(phy)

X  = matrix(0, nnode, ncol(obj$dens.mean), dimnames=list(
  NULL, colnames(obj$dens.mean)))

begin = nrow(out$pars)-2500
end = nrow(out$pars)

for (i in begin:end) {
  obj = macroevolution::make.rcm.dmm.from.sample(i, resultfile) 
  X[1:ntip, ] = X[1:ntip, ] + obj$dens.map[obj$tip.state, ] / end
  X[macroevolution::root(phy):nnode, ] =  
    X[macroevolution::root(phy):nnode, ] +
    t(apply(obj$asr, 2, function(mp) {
      colSums(sweep(obj$dens.map, 1, mp, "*"))})) / 2501
}

saveRDS(X, file=Exfile)  

z = readRDS("Enodestate_1000_1.rds")
nrow(z); 71+70
ncol(z)  
ncat <- ncol(z) #in case the categories change during the analysis

## Get diet states for each tip-
out = read.rcm.dmm(resultfile)  
phy = out$phy

map = which.max(rowSums(out$pars[, 1:2]))

obj = make.rcm.dmm.from.sample(map, resultfile)
asr = obj$asr

node.state = c(obj$tip.state, apply(obj$asr, 2, which.max))

node.state = obj$smap(1)[,1]
y = obj$dens.map[node.state, ]

df <- cbind(macroevolution::tiplabels(phy), node.state[1:34])
write.csv(df, file = "Micrurus_BHC_spp_dietstates_34.csv", row.names = F)

df1 <- cbind(macroevolution::tiplabels(phy), node.state[1:68])
write.csv(df1, file = "Micrurus_BHC_spp_dietstates_68_max_prob.csv", row.names = F)

df2 <- cbind(macroevolution::tiplabels(phy), node.state[35:68])
write.csv(df2, file = "Micrurus_BHC_spp_dietstates_34_asr_prob.csv", row.names = F)

states <- read.csv("Micrurus_BHC_spp_dietstates_68_max_prob.csv")
states2 <- read.csv("Micrurus_BHC_spp_dietstates_34_asr_prob.csv")

state_props <- as.data.frame(diet_props)[1:c(nrow(diet_props)-1),]
write.csv(state_props, file = "Micrurus_diet_state_props.csv")

## Get diet proportions
for (NSTATE in c(20L, 50L, 100L, 1000L)){
  mcmc = macroevolution::make.rcm.dmm(phy, snakediet, NSTATE)
  mcmc(niter=2^15, thin=2^4, 
       output.file=sprintf("Micrurus_BHC_mcmc-%s.out", NSTATE))
}

X = vector("list", 4)
w = numeric(4)
names(w) = names(X) = c(20,50,100,1000)

for (j in 1:4){
  mcmc = read.rcm.dmm(sprintf("Micrurus_BHC_mcmc-%s.out", names(X)[j]))
  
  D = xtabs(mcmc$dataset[,3] ~ mcmc$dataset[,1] + mcmc$dataset[,2])
  rownames(D) = macroevolution::tiplabels(mcmc$phy)[as.integer(rownames(D))+1L]
  colnames(D) = names(mcmc$dirichlet.prior)[as.integer(colnames(D))+1L]
  
  end = nrow(mcmc$pars)
  start = floor(end / 1.95)
  n = end-start+1
  
  w[j] = mean(rowSums(mcmc$pars[start:end,1:2]))
  
  post.states = mcmc$stateid[start:end,]
  
  X[[j]] = matrix(0, macroevolution::Ntip(mcmc$phy), ncat, 
                  dimnames=list(macroevolution::tiplabels(mcmc$phy), 
                                names(mcmc$dirichlet.prior)))
  #number of categories in the dataset
  
  invisible(apply(post.states, 1, function(p) {
    up = unique(p)
    op = order(up)
    p = setNames(match(p, up[op]), names(p))
    x = t(sapply(lapply(split(D, p), matrix, ncol=ncat), colSums))+1
    x = sweep(x, 1, rowSums(x), "/")
    X[[j]] <<- X[[j]] + x[p,] / n
  }))
}

w = exp(w - max(w)) / sum(exp(w - max(w)))
Y = matrix(0, macroevolution::Ntip(mcmc$phy), ncat, 
           dimnames=list(macroevolution::tiplabels(mcmc$phy), names(mcmc$dirichlet.prior)))

for (k in 1:4){
  Y = Y + w[k] * X[[k]]
  Y = Y[,sort(colnames(Y))]
}
write.csv(Y, file = "diet-proportions-Micrurus.csv")

asr <- obj$asr #stores ancestral state reconstruction results into matrix
colnames(asr) <- 1:ncol(asr) + length(tree$tip.label)
write.csv(asr, file = "Micrurus_ASR_states.csv")

## Figure 4A: plot DPMS states across phylogeny of Micrurus
states <- as.data.frame(df)
col <- c("indianred2", "deepskyblue", "sienna3", "seagreen3", 
         "royalblue3", "mediumpurple", "goldenrod1")
col_states <- col[as.numeric(states$V2)]

pdf(file = "DPMS_Micrurus_ASR.pdf", width = 5, height = 6)
par(mar = c(0,0,0,0))
plot.phylo(tree, show.tip.label = T, cex = 0.75, label.offset = 0.5)
par(fg="transparent")
ape::nodelabels(pie = t(asr), piecol = col, horiz = FALSE,
                cex = 0.5)
ape::tiplabels(pch = 21, bg = col_states, col = col_states,
               cex = 1.0)
par(fg="black")
legend("bottomleft", legend=unique(rownames(state_props)), 
       pt.bg=c(col), pch = 21, pt.cex = 1.3,
       cex=0.75, col = 'white', ncol = 2, bty = "n")
dev.off()

## Make heatmap of diet states for each species
state_props <- read.csv("Micrurus_diet_state_props.csv")
state_props <- state_props[,2:10]
state_props <- as.data.frame(state_props * 100) #converts to percent

state_order <- c("snakes", "lizards", "amphisbaenians", "caecilians", "fish", 
                 "amphibians", "reptile_eggs", "mammals", "invertebrates")
state_props <- state_props[,state_order]
colnames(state_props) <- c("Snakes", "Lizards", "Amphisbaenians", 
                           "Caecilians", "Fish", "Amphibians", "Reptile Eggs", 
                           "Mammals", "Invertebrates")

index <- match(states$V2, rownames(state_props))
diet_bars <- state_props[index,]
rownames(diet_bars) <- states$V1

diet_bars_long <- rownames_to_column(diet_bars, "Species")
diet_bars_long <- pivot_longer(diet_bars_long,
                               cols = colnames(diet_bars_long[2:10]),
                               names_to = c("Categories"),
                               values_to = "Frequency")
reorder <- c("Snakes", "Lizards", "Amphisbaenians", 
             "Caecilians", "Fish", "Amphibians", "Reptile Eggs", 
             "Mammals", "Invertebrates")

# Figure 4B: plot heatmap of DPMS diet states
pdf(width = 3, height = 6, file = "DPMS_Diet_Heatmap.pdf")
ggplot(diet_bars_long, aes(factor(Categories, level = c(reorder)), 
                           factor(Species, level = rownames(diet_bars)))) + 
  geom_tile(aes(fill = Frequency), colour="gray50", size=0.25) + 
  theme_bw() + labs(x = "", y = "") + 
  scale_x_discrete(position = "top") +
  scale_fill_gradientn(colours = c("gray100", "#FFE600", "#FF4800"), 
                       values = c(0,0.1,1) ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 0, vjust = 1, size = 7), 
        axis.text.y = element_blank(), 
        axis.ticks = element_blank(), 
        plot.background=element_blank(),
        panel.border=element_blank(),
        legend.direction="vertical",
        legend.margin=margin(grid::unit(0, "cm")),
        legend.key.width=grid::unit(0.2, "cm"),
        legend.title=element_text(colour="gray20", size=8, face = "bold"),
        legend.text=element_text(colour="gray20", size=7) )
dev.off()

## Generate barplot of DPMS niche states
trad_states <- state_props
trad_states <- t(trad_states)
colnames(trad_states) <- 1:7
trad_states <- apply(trad_states, 2, function(x){x*100/sum(x,na.rm=T)})
brew_order <- c("Snakes", "Lizards", "Amphisbaenians", 
                 "Caecilians", "Fish", "Amphibians", "Reptile Eggs", 
                 "Mammals", "Invertebrates")
names(brew_order) <- c("steelblue1", "seagreen3", "indianred", "plum1", 
                       "royalblue3", "darkorange", "slateblue", "gray", 
                       "goldenrod1")
trad_states <- trad_states[brew_order,]

pdf(file = "DPMS_Micrurus_states.pdf", width = 5, height = 5)
par(mar = c(0,4,1,5), 
    oma = c(3,3,1,2),
    cex.axis = 0.5,
    cex.lab = 0.75,
    mgp=c(2.0, 0.75, 0),
    xpd=TRUE, fg="black")
barplot(trad_states, col = names(brew_order), border = FALSE, 
        cex.axis = 0.75, cex.names = 0.75, 
        ylab = "Proportion of Diet (%)", 
        axes = TRUE, las = 1, mgp=c(2.5, 0.75, 0), 
        legend.text = rownames(trad_states),
        args.legend = list(bty = "n", inset = -0.45, x = "right", ncol = 1,
                           cex = 0.6, border = NA))
title(main = "Diet State Proportions", outer = T, line = -0.5)
dev.off()

## End script
