#############################################
# Title: 2-DataAnalysis-MantelTests.R
# Date: 16 June 2025
# Author: Katie O'Connor
# Collaborator: Ky L Mathews 
# Description: Mantel tests between A-matrices
# - Output data to .RData for analysis


## Setup ----
rm(list = ls())
require(vegan)
source("../00-functions/sparse2mat.R")

## Import data ----
load(paste0("3-RData/", "2026-12-17", "-Data4Analysis.RData"))

# Create an empty data frame to store the results
mantel_results <- data.frame(
  Level = character(),
  Matrix1 = character(),
  Matrix2 = character(),
  Mantel_r = numeric(),
  Significance = numeric(),
  stringsAsFactors = FALSE
)

# Loop through all pedigree depths
for(X in 1:length(ainv.ls)) {#X =1
  tmp.ainv <- ainv.ls[[X]][2:length(ainv.ls[[X]])]  #Manual, excludes pedigree file
  matrices <- list()
  # Change from sparse to full and extract the matrices for the current level
  for(Y in 1:length(tmp.ainv)){
    # matrices[[Y]] <- sp2Matrix(tmp.ainv[[Y]])
    matrices[[Y]] <- sparse2mat(tmp.ainv[[Y]])
  }
  names(matrices) <- names(tmp.ainv)
  
  # Perform Mantel tests for every combination of matrices within a pedigree depth
  matrix_names <- names(matrices)
  
  for (i in 1:(length(matrices) - 1)) {# i=1
    
    for (j in (i + 1):length(matrices)) { #j=5
      
      print(paste("AINV=", names(ainv.ls)[X],"; Matrix1=", names(matrices)[i], "; Matrix2=", names(matrices)[j]))
      
      # Perform the Mantel test
      mantel_result <- mantel(matrices[[i]], matrices[[j]], method = "pearson", permutations = 999)
      
      # Extract the Mantel statistic and significance
      mantel_r <- mantel_result$statistic
      p_value <- mantel_result$signif
      
      # Add the results to the data frame
      mantel_results <- rbind(
        mantel_results,
        data.frame(
          Level = names(ainv.ls)[X],
          Matrix1 = matrix_names[i],
          Matrix2 = matrix_names[j],
          Mantel_r = mantel_r,
          Significance = p_value,
          stringsAsFactors = FALSE
        )
      )
    }
  }
}

mantel_results$Level <- factor(mantel_results$Level, levels = paste0("A", c(1:11, "F")))
mantel_results$Matrix1 <- factor(mantel_results$Matrix1,
                                 levels =  c("a.ainv", "p.nrm", "agh.2", "agh.8", "dgh.2"))
mantel_results$Matrix2 <- factor(mantel_results$Matrix2, 
                                 levels =  c("a.ainv", "p.nrm", "agh.2", "agh.8", "dgh.2"))
mantel_results <- mantel_results[order(mantel_results$Level,
                                       mantel_results$Matrix1,
                                       mantel_results$Matrix2),]


subset(mantel_results, Mantel_r < 0.5)
#Dominance matrices are different from all other.

subset(mantel_results, Significance > 0.05)
# Significantly dissimilar are at Level = AF and dominance versus all other matrices.

# Which pair/s of matrices has/have the lowest correlation/s?
mantel_results %>%
  filter(Mantel_r == min(Mantel_r, na.rm = TRUE))

## Output results ----
save(list = c("mantel_results"), file = paste0("3-RData/", lubridate::today(),"-MantelTests.RData"))

#####################
### END OF SCRIPT ###
#####################