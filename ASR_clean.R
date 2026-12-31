##############################################################################
######## BRIDGET'S CODE FOR OVULE PACKAGING ANCESTRAL STATE RECONSTRUCTION ###
#2026

#CLears settings and environment
rm(list=ls()) 
options(stringsAsFactors = FALSE)
graphics.off()

#Load necessary packages
require(phytools)
library(tidyverse)

#######################WORKING DIRECTORY###########################
#setwd("~")


######################## READ IN TREE #######################################
#read in tree (downloaded from supporting files of Landis et. al. 2018)

#read.nexus()
phloxtree <- read.nexus("MCC.fixed.nex")
#Shows a figure of the phylogeny
plotTree(phloxtree)
#Prints information about the phylogeny
phloxtree
#NOTE: Bootstrap values are NOT included in this tree file or any other published file.

#Dropping tips that we don't have in our data file
phloxtree <- drop.tip(
  phy = phloxtree,
  tip = phloxtree$tip.label[
    !grepl("^(Phlox|Microsteris)", phloxtree$tip.label,
           ignore.case = TRUE)
  ]
)

    
#Prints the phylogeny with only Phlox and Microsteris genera included
plotTree(phloxtree)


############################### READ IN DATA #################################
#Read in csv file 
phlox_data <- read.csv("ASR_Phlox_species_clean.csv")
#Prints the full dataframe 
str(phlox_data)

#Ensure that empty ovule packaging cells are defined as NA
phlox_data[phlox_data == ""] <- NA

########################## PREPARING DATA FOR ANALYSES #######################

#Sets all of the traits that we're using as categorical data
phlox_data$species <- as.factor(phlox_data$species)
phlox_data$ovule_packaging <- as.factor(phlox_data$ovule_packaging)

#Checks that both datasets have the same species in them
common_species <- intersect(
  phloxtree$tip.label, 
  phlox_data$species
)

setdiff(phloxtree$tip.label, phlox_data$species)

setdiff(phlox_data$species, phloxtree$tip.label)

#Checking that all names are appropriately matched
traits_matched <- phlox_data[
  match(phloxtree$tip.label, phlox_data$species),
]

# Create named vector
trait_vector <- setNames(
  traits_matched$ovule_packaging,
  traits_matched$species
)

trait_vector

# Confirm matching
identical(names(trait_vector), phloxtree$tip.label)


########################### SIMPLE ASR FOR OVULE DATA ###########################

###############Testing different evolutionary rates (This doesn't work yet)
# Equal rates
fit_ER <- ace(
  trait_vector,
  phloxtree,
  type = "discrete",
  model = "ER"
)

# Symmetrical rates
fit_SYM <- ace(
  trait_vector,
  phloxtree,
  type = "discrete",
  model = "SYM"
)

# All rates different
fit_ARD <- ace(
  trait_vector,
  phloxtree,
  type = "discrete",
  model = "ARD"
)

#ARD model is best fit, but the difference in AIC scores is similar enough that it doesn't matter much.
##See supplementary methods and results for a discussion of why we chose the simple ER model. 
#ARD way overestimates transition rates.
AIC(fit_ARD)
AIC(fit_ER)
AIC(fit_SYM)

#Moving forward with ER model
#### ARD wildly overinflates transition rates, because multi is only found on the very tips.
fit <- fit_ER

# Ancestral state probabilities
fit$lik.anc

ancestral_states <- colnames(fit$lik.anc)[
  apply(fit$lik.anc, 1, which.max)
]

ancestral_states

plot(phloxtree,
     cex = 0.7,
     label.offset = 0.5)

nodelabels(
  pie = fit$lik.anc,
  piecol = c("plum4", "olivedrab3"),
  cex = 0.3
)

tiplabels(
  pch = 21,
  bg = c("plum4", "olivedrab3")[
    as.numeric(trait_vector)
  ],
  cex = 1,
  offset = 0.2
)
