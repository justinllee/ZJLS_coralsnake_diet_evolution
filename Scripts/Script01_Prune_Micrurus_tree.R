### Script objectives:
### This script prepares the phylogeny used in this study.
### The base tree is from Title et al. (2024).
### Refer to materials and methods section for further explanations on changes.

## Prepare directories
path <- "/PATH/"
path <- setwd(path)

## Prepare packages
library(ape)
library(phytools)

## Import tree
setwd("/PATH/Datasets")
tree <- ape::read.tree("best_ultrametric_fulltree_ddBD_revision.tre")

## Subset Elapids from tree
span <- c("Micruroides_euryxanthus", "Micrurus_pyrrhocryptus")
mrca <- ape::getMRCA(tree, tip = span)
tree.coral <- ape::extract.clade(tree, node = mrca)

## Drop species that were synonymized by Valencia et al. (2026)
adj.tree <- ape::drop.tip(adj.tree, tip = c("Micrurus_albicinctus", 
                                            "Micrurus_annellatus"))

## Set edge to add Micrurus distans
distans_edge <- tree.coral$edge.length[65] + tree.coral$edge.length[66]
adj.tree <- phytools::bind.tip(tree = tree.coral, 
                               tip.label = "Micrurus distans", 
                               edge.length = distans_edge + 0.75, 
                               where = 54, position = 0.75)

## Drop Micrurus mosquitensis to aggregate M. nigrocinctus
adj.tree <- ape::drop.tip(adj.tree, tip = c("Micrurus_mosquitensis"))

## Write new tree
write.tree(adj.tree, file = "Micrurus_appended_tree.tre")
