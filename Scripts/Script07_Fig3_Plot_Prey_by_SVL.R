### Script objectives:
### This script executes a Phylogenetic Generalized Linear Mixed Model 
### to analyze the relationship between predator length and prey length
### in the coralsnake diet dataset

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Import datasets
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data_JLL_R1.csv')
coral[coral == ""] <- NA
xx <- coral
xx <- xx[is.na(xx$prey_traditional) == FALSE,]
colnames(xx)[1] <- 'obs'

## Subset by SVL
svl <- xx[!is.na(xx$predator_svl), ] 
svl$predator_svl <- as.numeric(svl$predator_svl)

## Figure 3: Plot prey categories and by predator SVL
pdf(file = "Prey_by_SVL.pdf", width = 5, height = 3.5)
par(mar = c(3.5,2.5,1,1) + 0.5,
    oma = c(1,1,1,1))
stripchart(svl$predator_svl ~ svl$prey_traditional, data = svl,
           method = "overplot", xlab = "SVL (mm)", ylab = "", col = "gray25",
           pch = 21, cex = 0.75, cex.axis = 0.5, frame = T,
           las = 1, mgp = c(2,0.6,0))
dev.off()

## End script
