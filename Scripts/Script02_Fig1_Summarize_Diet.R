### Script objectives:
### This script contains the summary statistics used to analyze the
### coralsnake dietary dataset.

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare packages
library(ape)

## Import dataset
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data.csv')
coral[coral == ""] <- NA
xx <- coral
xx <- xx[is.na(xx$prey_category) == FALSE,]
colnames(xx)[1] <- 'obs'

## Function to summarize diet dataset (based on number of prey items)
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
      kk <- df$prey_category[jj]
      uv <- df$predator_voucher[jj]
      vv <- match(df$predator_voucher, uv)
      ww <- which(vv == 1)
      tmp <- df[ww, ]
      if( any(is.na(tmp$predator_voucher)) == TRUE ){
        isEqual <- df$predator_count[jj] == df$prey_count[jj]
        if( isEqual == FALSE & df$predator_count[jj] > 1 ){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$predator_count[jj]
        } else if( isEqual == FALSE & df$predator_count[jj] == 1 ){
          count_mat[ii, kk] <- count_mat[ii, kk] + df$prey_count[jj]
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

## Table 1: Use function to summarize data
diet.sum <- summarize_diet(xx$predator, xx$prey_category, xx)
write.csv(diet.sum, file = "coral_diet_summary.csv")

## Separate data by sex
male <- xx[xx$predator_sex %in% "M",]
male.sum <- summarize_diet(male$predator, male$prey_category, male)

female <- xx[xx$predator_sex %in% "F",]
female.sum <- summarize_diet(female$predator, female$prey_category, female)

# males
Malefreq <- unlist(male.sum["total_prey",1:8])
order <- names(sort(Malefreq, decreasing = T))
Malefreq <- Malefreq[order]
relMalefreq <- round( (Malefreq / sum(Malefreq))*100, 2)

# females
Femalefreq <- unlist(female.sum["total_prey",1:7])
Femalefreq[8] <- 0
names(Femalefreq)[8] <- "amphibians"
Femalefreq <- Femalefreq[order]
relFemalefreq <- round ( (Femalefreq / sum(Femalefreq))*100, 2 )

## Perform Chi-Squared Test between sexes
diet_freq_sex <- rbind(Malefreq, Femalefreq)
test.results <- matrix(data = NA, nrow = ncol(diet_freq_sex), ncol = 3)
for(c in 1:ncol(diet_freq_sex)){
  prey_cat <- diet_freq_sex[,c]
  other_cats <- rowSums(diet_freq_sex) - prey_cat
  contingency <- cbind(prey_cat, other_cats)
  chisq.res <- chisq.test(contingency, correct = FALSE)
  
  test.results[c,1] <- chisq.res$statistic
  test.results[c,2] <- chisq.res$parameter
  test.results[c,3] <- chisq.res$p.value
  rm(chisq.res)
}
colnames(test.results) <- c("Chi-squared", "df", "p-value")
rownames(test.results) <- colnames(diet_freq_sex)
test.results <- as.data.frame(test.results)
test.results$`p-value` <- round(test.results$`p-value`, digit = 5)

## Create summaries of Monadal + Triadal groups
agg <- read.csv('/PATH/Datasets/aggregate_taxa.csv')
colnames(agg)[1] <- "species"
agg$species <- chartr(" ", "_", agg$species)
setdiff(agg$species, xx$predator) #species with no data
index <- match(xx$predator, agg$species)
xx$clade <- agg$clade[index]

# Monadal
monad <- xx[xx$clade == "Monadal",]
monad.sum <- summarize_diet(monad$predator, monad$prey_category, monad)

# Triadal
triad <- xx[xx$clade == "Triadal",]
triad.sum <- summarize_diet(triad$predator, triad$prey_category, triad)

## Generate frequency tables
freq <- unlist(diet.sum["total_prey",1:9])
order <- names(sort(freq, decreasing = T))
freq <- freq[order]
relfreq <- (freq / sum(freq))*100

# Monadal
Mfreq <- unlist(monad.sum["total_prey",1:9])
Mfreq <- Mfreq[order]
relMfreq <- round( (Mfreq / sum(Mfreq))*100, 2)

# Triadal
Tfreq <- unlist(triad.sum["total_prey",1:8])
Tfreq[9] <- 0
names(Tfreq)[9] <- "amphibians"
Tfreq <- Tfreq[order]
relTfreq <- round ( (Tfreq / sum(Tfreq))*100, 2 )

## Perform Chi-Squared Test between Monadal and Triadal clades
diet_freq <- rbind(Mfreq, Tfreq)
test.results <- matrix(data = NA, nrow = ncol(diet_freq), ncol = 3)
for(c in 1:ncol(diet_freq)){
  prey_cat <- diet_freq[,c]
  other_cats <- rowSums(diet_freq) - prey_cat
  contingency <- cbind(prey_cat, other_cats)
  chisq.res <- chisq.test(contingency, correct = FALSE)

  test.results[c,1] <- chisq.res$statistic
  test.results[c,2] <- chisq.res$parameter
  test.results[c,3] <- chisq.res$p.value
  rm(chisq.res)
}
colnames(test.results) <- c("Chi-squared", "df", "p-value")
rownames(test.results) <- colnames(diet_freq)
test.results <- as.data.frame(test.results)
test.results$`p-value` <- round(test.results$`p-value`, digit = 5)

## Figure 1: Plot relative frequency of prey items
diet_freq <- rbind(relfreq, relMfreq, relTfreq)
color <- c("gray60", "indianred1", "antiquewhite")
colnames(diet_freq) <- c("Snakes", "Lizards", "Amphisbaenians",
                         "Caecilians", "Fish", "Invertebrates", 
                         "Reptile Eggs", "Mammals", "Amphibians")

plot.new()
pdf(file = "Figure1_Micrurus_diet_frequencies.pdf", width = 5, height = 5)
par(oma = c(2,2,1,1))
barplot(diet_freq, col=color, border="black", 
        horiz = T, beside=T, las = 2, las = 1,
        cex.axis = 0.75, cex = 0.75, mgp=c(1.5,0.5,0), axes = TRUE,
        xlim = c(0, 80), xlab = "Relative prey frequency (%)")
legend("topright", legend = c("Total", "Monadal", "Triadal"), cex = 0.8,
       pch = 22, col = "black", pt.bg = color, bty = "n", pt.cex = 1.5)
box()
dev.off()

## Create summaries by geographic region
georeferenced <- xx[is.na(xx$locality_adm0_name) == FALSE,]
countries <- unique(georeferenced$locality_adm0_name)
n.amer <- c("United States", "Mexico")
c.amer <-  c("Costa Rica", "Nicaragua", "Honduras", "Panama", "Guatemala", "Belize")
s.amer <- countries[countries %in% c(n.amer, c.amer) == FALSE]

# North America
geo.NA <- georeferenced[georeferenced$locality_adm0_name %in% n.amer, ]
geo.NA.sum <- summarize_diet(geo.NA$predator, geo.NA$prey_category, geo.NA)
NAfreq <- unlist(geo.NA.sum["total_prey",1:8])
NAfreq <- round(( NAfreq / sum(geo.NA.sum["total_prey",1:8]) * geo.NA.sum["total_prey",9] ), 2)
NAfreq[9] <- 0
names(NAfreq)[9] <- "caecilians"
NAfreq <- NAfreq[sort(names(NAfreq))]

# Central America
geo.CA <- georeferenced[georeferenced$locality_adm0_name %in% c.amer, ]
geo.CA.sum <- summarize_diet(geo.CA$predator, geo.CA$prey_category, geo.CA)
CAfreq <- unlist(geo.CA.sum["total_prey",1:7])
CAfreq <- round(( CAfreq / sum(geo.CA.sum["total_prey",1:7]) * geo.CA.sum["total_prey",8] ), 2)
CAfreq[8:9] <- 0
names(CAfreq)[8:9] <- c("amphisbaenians", "mammals")
CAfreq <- CAfreq[sort(names(CAfreq))]

# South America
geo.SA <- georeferenced[georeferenced$locality_adm0_name %in% s.amer, ]
geo.SA.sum <- summarize_diet(geo.SA$predator, geo.SA$prey_category, geo.SA)
SAfreq <- unlist(geo.SA.sum["total_prey",1:8])
SAfreq <- round(( SAfreq / sum(geo.SA.sum["total_prey",1:8]) * geo.SA.sum["total_prey",9] ), 2)
SAfreq[9] <- 0
names(SAfreq)[9] <- "amphibians"
SAfreq <- SAfreq[sort(names(SAfreq))]

## Set up geographic regions
chi <- rbind(NAfreq, CAfreq, SAfreq) 
chi <- as.table(chi)
chi_percent <- as.data.frame(rbind( chi[1,] / sum(chi[1,]) * 100, 
                                    chi[2,] / sum(chi[2,]) * 100, 
                                    chi[3,] / sum(chi[3,]) * 100 ), 
                             row.names = c("NA", "CA", "SA"))
chi1 <- as.data.frame(rbind(NAfreq, SAfreq), row.names = c("NA", "SA"))
chi2 <- as.data.frame(rbind(NAfreq, CAfreq), row.names = c("NA", "CA"))
chi3 <- as.data.frame(rbind(CAfreq, SAfreq), row.names = c("CA", "SA"))
chi4 <- as.data.frame(rbind(NAfreq + CAfreq, SAfreq), row.names = c("NA+CA", "SA"))
chi5 <- as.data.frame(rbind(NAfreq, CAfreq + SAfreq), row.names = c("NA", "CA+SA"))
chi_geog <- list("NA+SA" = chi1, "NA+CA" = chi2, 
                 "CA+SA" = chi3, "(NA+CA) + SA" = chi4,
                 "NA + (CA+SA)" = chi5)

## Chi-Squared Test of Independence
chi.test.res <- function(chi){
  test.results <- matrix(data = NA, nrow = ncol(chi), ncol = 3)
  for(c in 1:ncol(chi)){
        prey_cat <- chi[,c]
        other_cats <- rowSums(chi) - prey_cat
        contingency <- cbind(prey_cat, other_cats)
        chisq.res <- chisq.test(contingency, correct = FALSE)
        
        test.results[c,1] <- chisq.res$statistic
        test.results[c,2] <- chisq.res$parameter
        test.results[c,3] <- chisq.res$p.value
  }
  colnames(test.results) <- c("Chi-squared", "df", "p-value")
  rownames(test.results) <- colnames(chi)
  test.results <- as.data.frame(test.results)
  test.results$`Chi-squared` <- round(test.results$`Chi-squared`, digit = 5)
  test.results$`p-value` <- round(test.results$`p-value`, digit = 5)
  return(test.results)
}

geog_res <- lapply(chi_geog, FUN = chi.test.res)
geog_res

## End script
