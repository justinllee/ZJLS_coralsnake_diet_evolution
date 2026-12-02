### Script objectives:
### This script calculates the relative biomass of each prey category in the
### coralsnake diet dataset based on surrogate species. Most of these 
### surrogates come from nutritional values from Zuffi et al. (2010), 
### but nutrient values for fish come from Herawati et al. (2018). Refer to
### the main text for bibliographic references.

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Prepare packages
library(ape)

## Import dataset
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data_JLL_R1.csv')

## Subset data to observations with prey and predator mass
mass <- coral[!is.na(coral$predator_mass) & !is.na(coral$prey_mass), ]

## Calculate biomass
mass_tab <- table(mass$prey_traditional)
rel_mass_tab <- (mass_tab / sum(mass_tab)) * 100
sum(mass$prey_mass)

mcat <- unique(mass$prey_traditional)
biomass <- NULL

for(mc in 1:length(mcat)){
  mt <- mcat[mc]
  sum_mass <- mass$prey_mass[mass$prey_traditional == mt]
  biomass[mc] <- sum(sum_mass)
  rm(sum_mass)
}
names(biomass) <- mcat
rel_mass <- ( biomass / sum(biomass) ) * 100
biomass <- biomass[names(mass_tab)]
rel_mass <- rel_mass[names(mass_tab)]

## Create formulas to calculate calories
reptiles <- function(mass){ 
  protein = 0.7434 * 4 * mass
  lipid = 0.1040 * 9 * mass
  kCal = protein + lipid
  return(kCal)
}
amphibians <- function(mass){ 
  protein = 0.155 * 4 * mass
  lipid = 0.03 * 9 * mass
  kCal = protein + lipid
  return(kCal)
} 
fish <- function(mass){ 
  protein = 0.7690 * 4 * mass
  lipid = 0.0324 * 9 * mass
  kCal = protein + lipid
  return(kCal)
} 
mammals <- function(mass){ 
  protein = 0.6324 * 4 * mass
  lipid = 0.1918 * 9 * mass
  kCal = protein + lipid
  return(kCal)
} 
invertebrates <- function(mass){ 
  protein = 0.6103 * 4 * mass
  lipid = 0.2092 * 9 * mass
  kCal = protein + lipid
  return(kCal)
} 

## Calculate caloric intake
rep_cal <- reptiles(mass = biomass[c("snakes", "lizards", 
                                     "amphisbaenians", "reptile_eggs")])
amph_cal <- amphibians(mass = biomass[c("caecilians", "amphibians")])
fish_cal <- fish(mass = biomass[c("fish")])
inv_cal <- invertebrates(mass = biomass[c("invertebrates")])
calories <- c(rep_cal, amph_cal, fish_cal, inv_cal)
calories <- calories[names(mass_tab)]
rel_calories <- (calories / sum(calories)) * 100

## Summarize data
mass_freq <- rbind(mass_tab, rel_mass_tab, biomass, rel_mass, calories, rel_calories)

## End script
