# Description 

This GitHub repository contains the raw data and R-scripts for the manuscript entitled "The evolution of feeding ecology in New World coralsnakes (Squamata: Elapidae: Micrurus and Micruroides)", accepted in the Zoological Journal of the Linnean Society. 



## Files included in Datasets folder:

- **'Micrurus_squamatabase_data.csv':**
Dataset containing all coralsnake predator-prey observations used in this study, including dissected stomach contents and primary literature data. All predator-prey observations are notated in SquamataBase format (see Grundler 2020). An additional column is included noting the categorical assignment of all prey items. Cells or fields represented by missing data were coded as "NA". Explanations of all fields/columns in the dataset are summarized below in the Appendix section (but also refer to the SquamataBase GitHub page: https://github.com/blueraleigh/squamatabase, for more details).

- **'Micrurus_appended_tree.tre':**
Modified phylogenetic tree of Micrurus and Micruroides based on the phylogeny of Title et al. (2024) (original tree is included as file 'best_ultrametric_fulltree_ddBD_revision.tre'). This tree also includes enhancements made based on robust evidence from recent taxonomic and systematic literature. Details of enhancements are included in the manuscript text, and code used to enhance the tree are included in the R-script 'Script01_Prune_Micrurus_tree.R'.

- **'best_ultrametric_fulltree_ddBD_revision.tre':**
Raw phylogenetic tree of squamates from Title et al. (2024) (see references section in manuscript text).

- **'aggregate_taxa.csv':**
Modified species list denoting which coralsnake taxa were aggregated under tips in the phylogeny 'Micrurus_appended_tree.tre' (see above) and used in subsequent analyses.



## R-packages (dependencies not listed):
- ape_5.8-1
- phytools_2.4-4
- MCMCglmm_2.36
- coda_0.19-4.1
- dplyr_1.2.1
- tidyr_1.3.2
- RColorBrewer_1.1-3
- macroevolution_1.0
- tidyverse_2.0.0
- ggplot2_4.0.3
- cowplot_1.2.0
- gridGraphics_0.5-1
- nlme_3.1-168


R version 4.5.0 (2025-04-11)

Running under: macOS Sequoia 15.7.7



## R-scripts:

- **'Script01_Prune_Micrurus_tree.R':**
This script prepares the phylogeny used in this study. The base tree is from Title et al. (2024). Refer to materials and methods section of the manuscript text for further explanations of changes, as well as 'aggregate_taxa.csv'.

- **'Script02_Fig1_Summarize_Diet.R':**
This script contains all basic summary statistics used to analyze the coralsnake dietary dataset and provides code for plotting Figure 1.

- **'Script03_Count_Prey_Taxa.R':**
This script contains a generalized function to analyze the coralsnake diet dataset based on prey categories used in this study.

- **'Script04_Calculate_Biomass.R':**
This script calculates the relative biomass of each prey category in the coralsnake diet dataset based on surrogate species. Most of these surrogates come from nutritional values from Zuffi et al. (2010), but nutrient values for fish come from Herawati et al. (2018).

- **'Script05_Phylogenetic_GLMM_Mass.R':**
This script executes a Phylogenetic Generalized Linear Mixed Model to analyze the relationship between predator mass and prey mass in the coralsnake diet dataset,

- **'Script06_Phylogenetic_GLMM_Length.R':**
This script executes a Phylogenetic Generalized Linear Mixed Model to analyze the relationship between predator length and prey length in the coralsnake diet dataset,

- **'Script07_Fig2_Plot_Predator_Prey_Mass_Length.R':**
This script plots the relationship between predator length and prey length in the coralsnake diet dataset

- **'Script08_Fig3_Plot_Prey_by_SVL.R':**
This script executes a Phylogenetic Generalized Linear Mixed Model to analyze the relationship between predator length and prey length in the coralsnake diet dataset

- **'Script09_Generate_DPMS_datasets.R':**
This script prepares the coralsnake diet dataset into a format that can be used for a Dirichlet-process Multinomial State (DPMS) model in subsequent scripts.

- **'Script10_Fig4_DPMS_analysis.R':**
This script conducts the Dirichlet-Process Multinomial state model on the coralsnake diet dataset and plots those states on a modified phylogeny by Title et al. (2024).

- **'Script11_Diet_Breadth.R':**
Based on the results of the Dirichlet-Process Multinomial state model in Script 10, this script calculates diet breadth scores based on an Inverse Simpson index to determine the relationship between diet sample size (specimen number) and dietary niche breadth.



## References:
Grundler MC. 2020. SquamataBase: a natural history database and R package for comparative biology of snake feeding habits. Biodiversity Data Journal 8: e49943. https://doi.org/10.3897/BDJ.8.e49943. [GitHub repository: https://github.com/blueraleigh/squamatabase]

Grundler M, Rabosky DL. 2020. Complex ecological phenotypes on phylogenetic trees: a Markov process model for comparative analysis of multivariate count data. Systematic Biology 69: 1200–1211. https://doi.org/10.1093/sysbio/syaa031. [GitHub repository: https://github.com/blueraleigh/macroevolution]

Herawati VE, Nugroho RA, Pinandoyo, Hutabarat J, Prayitno B, Karnaradjasa O. 2018. The growth performance and nutrient quality of asian swamp eel Monopterus albus in central Java Indonesia in a freshwater aquaculture system with different feeds. Journal of Aquatic Food Product Technology 27: 658–666. https://doi.org/10.1080/10498850.2018.1483990.

Lee JL, McDiarmid RW, Greene HW, Rabosky DL. 2026. Trophic niche representation affects macroevolutionary inference: a case study in elapid snakes. The American Naturalist (in press, online first). https://doi.org/10.1086/743821. [GitHub repository: https://github.com/justinllee/AmNat_trophic_categorization]

Title, P.O., S. Singhal, M.C. Grundler, G.C. Costa, R.A. Pyron, T.J. Colston,, M.R. Grundler, et al. 2024. The macroevolutionary singularity of snakes. Science 383:918–923. https://doi.org/10.1126/science.adh2449. [GitHub repository: https://github.com/macroevolution/squamata]

Zuffi MAL, Fornasiero S, Picchiotti R, Poli P, Mele M. 2010. Adaptive significance of food income in European snakes: body size is related to prey energetics. Biological Journal of the Linnean Society 100: 307–317. https://doi.org/10.1111/j.1095-8312.2010.01411.x.



## Appendix:

#### Database fields used in 'Micrurus_squamatabase_data.csv'
 - "no": The number of existing diet records in SquamataBase. New diet records are noted as NA.
 
 - "predator": Scientific name of predator. Some names have been updated to match the tip labels of the Title et al. (2024) tree, or to match recent taxonomic updates.
 
 - "predator_verbatim": Scientific name of predator reported in the original source of the diet record. 
 
 - "predator_rank": Linnean rank of predator.
 
 - "predator_taxon": Semicolon separated list of taxonomic ranks applicable to predator. 	
 
 - "predator_age": Age of predator specimen.
 
 - "predator_sex": Sex of predator specimen.
 
 - "predator_count": Number of individual predators involved in diet record.
 
 - "predator_mass": Mass (in grams) of predator.
 
 - "predator_svl": Snout-to-vent length (generally, from snout tip to vent) of predator. All measurements in millimeters.
 
 - "predator_tl": Total length (snout-to-vent length + tail length) of predator. All measurements in millimeters.
 
 - "predator_voucher": A museum voucher number or random alphanumeric code applied for each predator specimen. Random alphanumeric codes were not given for new literature diet records reported herein.
 
 - "prey": Scientific name of predator. Some names have been updated to match recent taxonomic updates.
 
 - "prey_verbatim": Scientific name of prey reported in the original source of the diet record. 
 
 - "prey_rank": Linnean rank of prey.
 
 - "prey_taxon": Semicolon separated list of taxonomic ranks applicable to prey.
 
 - "prey_age": Age of individual prey item.
 
 - "prey_sex": Sex of individual prey item.
 
 - "prey_count": Number of prey items involved in diet record.
 
 - "prey_mass": Mass (in grams) of prey item.
 
 - "prey_tl": Total length of prey item. All measurements in millimeters.
 
 - "prey_ingested": Direction prey item was ingested (e.g., head first, tail first, bent double).
 
 - "prey_voucher": A museum voucher number or random alphanumeric code applied for each prey item. Random alphanumeric codes were not given for new literature diet records reported herein.
 
 - "locality_adm0_name": Country where diet record occurred.
 
 - "locality_adm1_name": State/provincial level region where diet record occurred.
 
 - "locality_adm2_name": County/municipality level region where diet record occurred.
 
 - "locality_misc": Additional information relevant to location of diet record.
 
 - "locality_longitude": Longitude (in decimal form) of diet record.
 
 - "locality_latitude": Latitude (in decimal form) of diet record.
 
 - "event_basis": The basis for the diet record (e.g., direct observation, dissected stomach/gut contents, etc.)
 
 - "event_setting": Note stating whether the diet record was observed naturally or in a captive setting.
 
 - "event_date": The date when the diet record was presumed to have occurred (given in YYYY-MM-DD format). The collection date is given under this field for records derived from dissected stomach contents.
 
 - "event_start": The time when the diet record started (in 24-hour HH":MM format).
 
 - "event_end": The time when the diet record ended (in 24-hour HH":MM format).
 
 - "event_outcome": The outcome of the predation event in the diet record (in most cases, this is prey_eaten, but direct observations based on field encounters may have other outcomes such as predation_interrupted_by_observer)
 
 - "event_habitat": Habitat descriptor noting the setting of diet record (e.g., terrestrial, fossorial, arboreal, aquatic)
 
 - "event_habitat_verbatim": Verbatim description of habitat for diet record.
 
 - "event_remark": Any relevant notes of diet record that do not fall under other database fields.
 
 - "reference": The reference/citation of diet record. Novel diet records reported by us are recorded using the entry this study.
 
 - "prey_traditional": Dietary categorization of prey item under the traditional [T1] category scheme.
 
 - "prey_phylo1": Dietary categorization of prey item under order rank [T2] scheme.
 
 - "prey_phylo2": Dietary categorization of prey item under family rank [T3] scheme.
 
 - "prey_functional1": Dietary categorization of prey item under functional/ecological [E1] category scheme.
 
 - "prey_functional2": Dietary categorization of prey item under the habitat [E2] category scheme.
 
 - "prey_type": Dietary categorization of prey item under the Mass-Bulk Theory (MBT) prey type [E3] category scheme.
 
 - "radiation": Assigned elapid subgroup of each predator species for diet record.

 - "prey_category": Dietary categorization of prey item under the traditional category scheme. This resembles the [T1] category scheme developed by Lee et al. (2026; in press).
