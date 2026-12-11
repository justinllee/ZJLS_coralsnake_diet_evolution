### Script objectives:
### Based on the results of the Dirichlet-Process Multinomial state model
### in Script 10, this script calculates diet breadth scores based on an 
### Inverse Simpson index to determine the relationship between diet 
### sample size (specimen number) and dietary niche breadth.

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare packages
library(ape)
library(nlme)

## Import datasets
setwd("/PATH/Datasets")
db <- read.csv('Phylo_DPMS_Micrurus/diet-proportions-Micrurus.csv', row.names = 1)
counts <- read.csv('coral_diet_summary_agg.csv', row.names = 1)
tree <- ape::read.tree('Micrurus_appended_tree.tre')

## Prepare diet breadth matrix
db <- data.matrix(db)
diet.breadth <- apply(db, 1, function(p) 1 / sum(p*p))
diet.breadth <- as.data.frame(diet.breadth)
taxa <- row.names(diet.breadth)
diet.breadth <- cbind(taxa, log(diet.breadth$diet.breadth))
labels <- c("species", "diet_breadth")
colnames(diet.breadth) <- labels
diet.breadth <- as.data.frame(diet.breadth)
diet.breadth <- diet.breadth[-31,] #drop Micrurus stewarti (N = 0)

## Merge datasets
reorder <- diet.breadth$species
counts <- counts[reorder,]
diet.breadth$specimens <- counts$total
diet.breadth$specimens <- log(diet.breadth$specimens)
diet.breadth$diet_breadth <- as.numeric(diet.breadth$diet_breadth)

## Perform PGLS
phylo.db <- ape::corPagel(value = 1, phy = tree, form = ~ species, fixed = FALSE)
model.db <- nlme::gls(diet_breadth ~ specimens, data = diet.breadth, 
                correlation = phylo.db, method = "ML")
summary(model.db)

## Plot
plot(diet.breadth$diet_breadth ~ diet.breadth$specimens, 
     cex = 3, pch = 20, xlab="Log Number of Specimens",
     ylab="Log Diet Breadth", cex.axis = 1, frame = T,
     las = 1, mgp = c(2,0.6,0))

## End script
                      
