###########################################
# Title: InvestigateHW-NA.R
# Author: Ky L Mathews
# Date: 22 December 2026
# Description; Investigating why HarvestWeek has NA values....
##########################################

#3 Setup -----
rm(list = ls())
require(tidyverse)

## Import data ----
load("G:/Delivery/R&DDel/HortForestSc/Horticulture/STRWBERY/BREED/BS22000/2025-26/2 Temperate 2025-26/1 Wandin/2025-26 Wandin trials/Analyses/Input/t2225-clean-spatial.RData")
d0 <- t2225_spatial


#Investigating why HarvestWeek has NA... 
kk <- subset(d0, is.na(HarvestWeek)==TRUE)

unique(kk$Trial)  #2023 trial has problems.
unique(kk$Trait)

# plantsperplot_healthy plantsperplot_suspect plantsperplot  all have HarvestWeeks of NA in 2023


## Now figure out what is going on with the yield traits for the A matrix work... 
yldtraits <- levels(d0$Trait)[grep("yldpp|avfrtwt", levels(d0$Trait))]
trait2keep <- yldtraits[grep("_w|_endMay", yldtraits)]

#Remove columns we don't need
names2rm <- c("SiteName", "TrialTypeName", "TrialNumber", "Genotype.orig", "WorkingPlantdate", "Age", "Measurement_Age")

d1 <- data.frame(droplevels(subset(d0, Trait %in% trait2keep, select = names(d0[!names(d0) %in% names2rm]))))

levels(d1$HarvestWeek)
tt <- sort(as.numeric(as.character(unique(d1$HarvestWeek[grep("endMay", d1$HarvestWeek, invert = TRUE)]))))
table(diff(tt))

subset(d1, is.na(HarvestWeek)==TRUE)

## Ky had to figure this out... otherwise ends up with NA in HarvestWeek...
d1$Week <- as.character(d1$HarvestWeek)
d1$Week[nchar(d1$Week)==1] <- paste0("0", d1$Week[nchar(d1$Week)==1])
d1$Week <- factor(d1$Week, levels = c(paste0("0", 3:9), 10:35, "endMay"))  #I was just running this line and not fixing the levels first.
sort(unique(d1$Week))

subset(d1, is.na(Week)==TRUE)


kk <- subset(d0, Year %in% 2022 & Plot %in% "VE04")
sort(unique(kk$HarvestWeek))

#####################
### END OF SCRIPT ###
#####################