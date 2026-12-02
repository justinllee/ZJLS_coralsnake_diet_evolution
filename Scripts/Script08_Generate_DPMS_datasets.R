### Script objectives:
### This script prepares the coralsnake diet dataset into a format
### that can be used for a Dirichlet-process Multinomial State (DPMS) model
### in 'Script09_Fig4_DPMS_analysis.R'

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare packages
library(ape)
library(macroevolution)

## Import datasets
agg <- read.csv("aggregate_taxa_R1.csv")
tree <- ape::read.tree("Micrurus_appended_tree_R1.tre")
coral <- read.csv("Micrurus_squamatabase_data_JLL_R1.csv")
coral[coral == ""] <- NA
xx <- coral
xx <- xx[is.na(xx$prey_traditional) == FALSE,]
colnames(xx)[1] <- 'obs'

## Drop missing taxa from diet dataset
colnames(agg)[1] <- "species"
agg$species <- chartr(" ", "_", agg$species)
agg$group <- chartr(" ", "_", agg$group)
setdiff(agg$species, xx$predator) #species with no data

## Aggregate taxa into group
index <- match(xx$predator, agg$species)
xx$clade <- agg$clade[index]
xx$predator <- agg$group[index]

## Function to summarize diet dataset
summarize_diet <- function(species, categories, data){
  usp <- unique(data$predator)
  mycats <- unique(categories)
  
  count_mat <- matrix(0, nrow=length(usp), ncol=length(mycats))
  rownames(count_mat) <- usp
  colnames(count_mat) <- mycats
  
  data$predator_count[is.na(data$predator_count)] <- 1
  data$prey_count[is.na(data$prey_count)] <- 1
  
  for(species in 1:nrow(count_mat)){
    sp <- rownames(count_mat)[species]
    df <- data[data$predator == sp, ]
    for( jj in 1:length(df$obs)){
      ii <- df$predator[jj]
      kk <- df$prey_traditional[jj]
      uv <- df$predator_voucher[jj]
      vv <- match(df$predator_voucher, uv)
      ww <- which(vv == 1)
      tmp <- df[ww, ]
      if( any(is.na(tmp$predator_voucher)) == TRUE ){
        isEqual <- df$predator_count[jj] == df$prey_count[jj]
        if( isEqual == FALSE ){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$predator_count[jj]
        } else if( isEqual == TRUE ){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$prey_count[jj]
        }
      } else if( any(is.na(tmp$predator_voucher)) == FALSE ){
        count_row <- nrow(tmp)
        if(count_row == 1){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$prey_count[jj]
        } else if(jj == ww[1]){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$prey_count[jj]
        } else if(jj != ww[1]){
          prey <- df$prey[jj]
          if(prey == tmp$prey[1]){
            count_mat[ii, kk] <- count_mat[ii, kk] + 0
          } else {
            count_mat[ii, kk] <- count_mat[ii, kk] + df$prey_count[jj]
          }
        }
      } 
    }
  }
  
  diet_summary <- as.data.frame(count_mat)
  total_prey <- NULL
  total_species <- NULL
  for(n in 1:nrow(diet_summary)){
    total_species[n] <- sum(diet_summary[n,])
  }
  
  diet_summary <- cbind(diet_summary, total_species)
  colnames(diet_summary)[ncol(diet_summary)] <- "total"
  for(m in 1:ncol(diet_summary)){
    total_prey[m] <- sum(diet_summary[,m])
  }
  
  diet_summary <- rbind(diet_summary, total_prey)
  rownames(diet_summary)[nrow(diet_summary)] <- "total_prey"
  print(diet_summary)
}

## Apply function to data
diet_summary <- summarize_diet(xx$predator, xx$prey_traditional, xx)
diet_summary <- diet_summary[1:43,1:9]

## Prepare Multinomial Dirichlet model analysis
bhc_dataset <- data.frame("species"= numeric(0), "food"= numeric(0), "count" = numeric(0))
species <- rownames(diet_summary)
categories <- colnames(diet_summary)

for(a in 1:length(species)){
  taxon <- diet_summary[rownames(diet_summary)[a], ]
  for(b in 1:length(categories)){
    count <- taxon[, b]
    if(count != 0){
      data <- c(rownames(diet_summary)[a], categories[b], count)
      bhc_dataset[nrow(bhc_dataset)+1, ] <- data
      bhc_dataset
    }
  }
}

write.csv(bhc_dataset, file = "bhc_dataset_Micrurus_R1.csv", row.names = FALSE)

## Create second dataset based on non-aggregated taxa
diet_summary <- read.csv("coral_diet_summary_R1.csv", row.names = 1)
diet_summary <- diet_summary[1:65,1:9]
diet_summary <- diet_summary[ rownames(diet_summary)  %in%  tree$tip.label , ]

## Generate second dataset
bhc_dataset2 <- data.frame("species"= numeric(0), "food"= numeric(0), "count" = numeric(0))
species <- rownames(diet_summary)
categories <- colnames(diet_summary)

for(a in 1:length(species)){
  taxon <- diet_summary[rownames(diet_summary)[a], ]
  for(b in 1:length(categories)){
    count <- taxon[, b]
    if(count != 0){
      data <- c(rownames(diet_summary)[a], categories[b], count)
      bhc_dataset2[nrow(bhc_dataset2)+1, ] <- data
      bhc_dataset2
    }
  }
}

write.csv(bhc_dataset, file = "bhc_dataset2_Micrurus_R1.csv", row.names = FALSE)

## End script
