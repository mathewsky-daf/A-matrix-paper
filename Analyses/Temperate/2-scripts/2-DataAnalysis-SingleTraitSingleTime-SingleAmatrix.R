#############################################
# Title: 2-DataAnalysis-SingleTraitSingleTime-SingleAmatrix.R
# Date: 17 Dec 2026
# Author: Ky L Mathews
# Collaborator: Katie O'Connor
# Description: Single Trait Single Time analysis
#  With Total genetic and pedigree. 
# - Output data to .RData for analysis


## Setup ----
rm(list = ls())
require(tidyverse)
require(openxlsx)
require(asreml)

## Import data ----
load(paste0("3-RData/2026-12-22-Data4Analysis.RData"))

ped0 <- read.xlsx("G:/Delivery/R&DDel/HortForestSc/Horticulture/STRWBERY/BREED/Pedigree/Full pedigree list.xlsx",
                  sheet = "Pedigree")

unique(d1$TYH)

## Data summary ----
d.sum <- d1 %>% group_by(TYH) %>%
  summarise(mean = mean(Value, na.rm = TRUE),
            nUniqueValue = length(unique(Value[is.na(Value)==FALSE])),
            nGeno = length(unique(Genotype[is.na(Value)==FALSE])),
            nGKeep = length(unique(GKeep)),
            nGKeepNA = length(unique(GKeep[is.na(Value)==TRUE])),
            nPlot = length(unique(Plot[is.na(Value)==FALSE])),
            pcNAplot = round(n_distinct(Plot[is.na(Value)==TRUE]) / n_distinct(Plot) * 100, 1),
#             # Genotypes where all plots have NA:
             pcNAgeno = round(sum(sapply(split(Value, factor(GKeep)), function(x) all(is.na(x)))) / n_distinct(GKeep) * 100, 1))
d.sum

#Determine year-weeks to remove cos no point analysing
subset(d.sum, pcNAplot>90)
subset(d.sum, nUniqueValue==1)

tyh2rm <- unique(c(subset(d.sum, pcNAplot>90)$TYH, subset(d.sum, nUniqueValue==1)$TYH))

d2 <- droplevels(subset(d1, !(TYH %in% tyh2rm)))

## Exploratory Data Analysis ----------------
names(d2)

p1 <- ggplot(droplevels(subset(d2, Trait %in% c("avfrtwt", "yldpp"))),
             aes(HarvestWeek, Value)) + geom_point() + 
             facet_grid(Trait ~ Year, scales = "free_y")
p1

ggsave(p1, file = "4-output/2026-12-22-Temperate-RawDataPlot.png")

## Loop over TYH level -----
s.ainv <- ainv.ls$AF$a.ainv
s.abar <- mean(attr(s.ainv,'inbreeding')[levels(d2$GKeep)])  

asreml.license.offline(2)
asreml.options(ai.sing = TRUE, workspace  ="16GB", pworkspace = "16GB")
start.time <- Sys.time()
ide.pred.ls <- list()
ped.pred.ls <- list()
results <- data.frame()
for(i in 161:nlevels(d2$TYH)){ # i=161 , n = 220
  print(paste("Iteration = ", i))
  tyh.tmp <- levels(d2$TYH)[i]
  d.tmp <- data.frame(droplevels(subset(d2, TYH == tyh.tmp)))
  
  asr1 <- asreml(fixed = Value ~ GDrop, 
                 random =~ GKeep + Block,
                 residual =~ units,
                 data = d.tmp,
                 na.action = na.method(x = "include", y = "include"))
  while(!asr1$converge) asr1 <- update(asr1)
  asr1 <- update(asr1, aom = TRUE)
  d.tmp$scres1 <- asr1$aom$R[, "stdCondRes"]
  d.tmp$Value.orig <- d.tmp$Value
  d.tmp$Value[abs(d.tmp$scres1)>4 & is.na(d.tmp$Value.orig)==FALSE] <- NA
  asr1 <- update(asr1, data = d.tmp)
  
  vc1 <- cbind.data.frame(term = rownames(summary(asr1)$varcomp), 
                          summary(asr1)$varcomp)
  pred1 <- predict(asr1, classify = "GKeep",
                   levels = levels(d.tmp$GKeep),
                   ignore = c("GDrop"),
                   maxit = 1)$pvals
  names(pred1) <- gsub("predicted.value", "BLUP.ide", names(pred1))
  names(pred1) <- gsub("std.error", "seBLUP.ide", names(pred1))
  pred1$TYH <- tyh.tmp
  
  vc1Singular <- FALSE 
  if(length(grep("S", vc1$bound))>0) vc1Singular <- TRUE
  
  # Calculate % replication
  tt <- table(table(d.tmp$GKeep[is.na(d.tmp$Value)==FALSE]))
  pRep <- (sum(tt)-sum(tt[names(tt) %in% c(0, 1)]))/sum(tt)*100
  
  #Collect terms
  nBlock = nlevels(d.tmp$Block)
  genvar = vc1$component[grep("GKeep", vc1$term)]
  blockvar1 = vc1$component[grep("Block", vc1$term, fixed = TRUE)]
  resvar1 = vc1$component[grep("units", vc1$term)]
  nrep = d.tmp %>% filter(!is.na(Value)) %>% count(Genotype) %>% filter(n > 0) %>%  
    summarise(mean_freq = mean(n)) %>% pull(mean_freq)  
  
  # Pedigree models
  asr2 <- asreml(fixed = Value ~ GDrop, 
                 random =~ vm(GKeep, s.ainv) + ide(GKeep, s.ainv) + Block,
                 residual =~ units,
                 data = d.tmp,
                 na.action = na.method(x = "include", y = "include"))
  while(!asr2$converge) asr2 <- update(asr2)
  vc2 <- cbind.data.frame(term = rownames(summary(asr2)$varcomp), summary(asr2)$varcomp)
  
  s.ainv.ai <- dwrPlus::AIsweep(s.ainv, keep = levels(d.tmp$GKeep))
  asr2.ai <- asreml(fixed = Value ~ GDrop, 
                 random =~ vm(GKeep, s.ainv.ai) + ide(GKeep, s.ainv.ai) + Block,
                 residual =~ units,
                 data = d.tmp,
                 na.action = na.method(x = "include", y = "include"))
  vc2.ai <- cbind.data.frame(term = rownames(summary(asr2.ai)$varcomp), summary(asr2.ai)$varcomp)
  
  # Extract required info
  #Predictions
  pred2.t <- predict(asr2, classify = "GKeep", 
                     levels = levels(d.tmp$GKeep),
                     ignore = c("GDrop"),
                     maxit = 1, pworkspace = "16GB")$pvals
  pred2.a <- predict(asr2, classify = "GKeep", 
                     levels = levels(d.tmp$GKeep),
                     ignore = c("GDrop"),
                     only = c("(Intercept)", "vm(GKeep, s.ainv)"), 
                     maxit = 1, pworkspace = "16GB")$pvals
  pred2 <- merge(pred2.t, pred2.a, by = "GKeep", suffixes = c(".total", ".add"))
  names(pred2) <- gsub("predicted.value", "BLUP", names(pred2))
  names(pred2) <- gsub("std.error", "seBLUP", names(pred2))
  pred2$TYH <- tyh.tmp
  
  #Predictions
  pred2.t.ai <- predict(asr2.ai, classify = "GKeep", 
                        levels = levels(d.tmp$GKeep),
                        ignore = c("GDrop"),
                        maxit = 1, pworkspace = "16GB")$pvals
  pred2.a.ai <- predict(asr2.ai, classify = "GKeep", 
                        levels = levels(d.tmp$GKeep),
                        ignore = c("GDrop"),
                        only = c("(Intercept)", "vm(GKeep, s.ainv.ai)"), 
                        maxit = 1, pworkspace = "16GB")$pvals
  pred2.ai <- merge(pred2.t.ai, pred2.a.ai, by = "GKeep", suffixes = c(".total", ".add"))
  names(pred2.ai) <- gsub("predicted.value", "BLUP", names(pred2.ai))
  names(pred2.ai) <- gsub("std.error", "seBLUP", names(pred2.ai))
  pred2.ai$TYH <- tyh.tmp
  
  pred2.df <- rbind.data.frame(cbind.data.frame(Atype = "FULL", pred2),
                               cbind.data.frame(Atype = "AIsweep", pred2.ai))
  
    #Check if any terms are singular#Check if any terms arpred2e singular
  vc2Singular <- FALSE 
  if(length(grep("S", vc2$bound))>0) vc2Singular <- TRUE
      
  nFamily <- n_distinct(ped0$Family[ped0$GenotypeName %in% unique(d.tmp$GKeep[is.na(d.tmp$Value)==FALSE & 
                                                                                    is.na(d.tmp$GKeep) == FALSE])])
  # Collect terms
  tgenvar = s.abar*vc2$component[grep("vm(GKeep", vc2$term, fixed = TRUE)] + vc2$component[grep("ide(GKeep", vc2$term, fixed = TRUE)]
  addvar = s.abar*vc2$component[grep("vm(GKeep", vc2$term, fixed = TRUE)]
  nonaddvar = vc2$component[grep("ide(GKeep", vc2$term, fixed = TRUE)]
  blockvar2 = vc2$component[grep("Block", vc2$term, fixed = TRUE)]
  resvar2 = vc2$component[grep("units", vc2$term)]
  pcAdd = (addvar / (addvar + nonaddvar)) * 100
  h2 = addvar/(addvar + nonaddvar + blockvar2/nBlock + resvar2/nrep)      # calculated as per Oakey 2006, and Falconer and Mackay 1996
      
      #KM0250502: I would simplify this to be for using model 1, and also, you've already pulled out most of the required terms - just use them.
  H2 = genvar /sum(genvar, blockvar1/nBlock + resvar1/nrep)      # calculated as per Oakey 2006, and Falconer and Mackay 1996 #broad sense heritability
  r2 = mean(1 - pred1$seBLUP.ide^2 / genvar)   #KM: this is sometimes negative - eeek, which it will be when GKeep < ResidualMS
  
  tgenvar.ai = s.abar*vc2.ai$component[grep("vm(GKeep", vc2.ai$term, fixed = TRUE)] + vc2.ai$component[grep("ide(GKeep", vc2.ai$term, fixed = TRUE)]
  addvar.ai = s.abar*vc2.ai$component[grep("vm(GKeep", vc2.ai$term, fixed = TRUE)]
  nonaddvar.ai = vc2.ai$component[grep("ide(GKeep", vc2.ai$term, fixed = TRUE)]
  blockvar2.ai = vc2.ai$component[grep("Block", vc2.ai$term, fixed = TRUE)]
  resvar2.ai = vc2.ai$component[grep("units", vc2.ai$term)]
      
  # Summarise results for this iteration
  iter_res <- data.frame(
                         TYH = tyh.tmp,
                         nPlot = n_distinct(d.tmp$Plot),
                         nGKeep = n_distinct(d.tmp$GKeep),
                         nGKeep.nNA = n_distinct(d.tmp$GKeep[is.na(d.tmp$Value)==FALSE]),
                         pcRep = pRep,
                         nFamily = nFamily,
                         converge1 = asr1$converge,
                         logl1 = asr1$loglik,
                         singular1 = vc1Singular,
                         converge2 = asr2$converge,
                         logl2 = asr2$loglik,
                         singular2 = vc2Singular,
                         logl2.ai = asr2.ai$loglik,
                         genvar = genvar,
                         resvar1 = resvar1,
                         tgenvar = tgenvar,
                         tgenvar.ai = tgenvar.ai,
                         addvar = addvar, 
                         addvar.ai = addvar.ai, 
                         nonaddvar = nonaddvar,
                         nonaddvar.ai = nonaddvar.ai,
                         resvar2 = resvar2,
                         resvar2.ai = resvar2.ai,
                         pcAdd = pcAdd,
                         h2 = h2,
                         H2 = H2,
                         r2 = r2)
      
      # Combine results
    results <- rbind(results, iter_res)
    ped.pred.ls[[i]] <- pred2.df
    ide.pred.ls[[i]] <- pred1
    
    save(list = c("i", "results", "ped.pred.ls", "ide.pred.ls"),
         file = "tmp.RData")
} # end i loop: tyh

ppred.df <- ped.pred.ls %>% bind_rows()
ipred.df <- ide.pred.ls %>% bind_rows()

pred.df <- merge(ipred.df, ppred.df, by = c("TYH", "GKeep"), all.y = TRUE)


save(list = c("results", "pred.df"), file = paste0("3-RData/", today(), "SingleTraitSingleTime-SingleMatrix.RData"))

end.time <- Sys.time()
end.time - start.time  #KLM 2hours 

save.image()


## Summariseing results ------------
names(results)
results <- results %>% add_column(Week = unlist(lapply(strsplit(results$TYH, split="_"), function(x) x[3])), .before = "nPlot")
results <- results %>% add_column(Year = unlist(lapply(strsplit(results$TYH, split="_"), function(x) x[2])), .before = "Week")
results <- results %>% add_column(Trait = unlist(lapply(strsplit(results$TYH, split="_"), function(x) x[1])), .before = "Year")

save.image()
head(results)

# Which ones didn't converge
subset(results, converge1 != TRUE) #0
subset(results, converge2 != TRUE) #0 good

#Singularities?
subset(results, singular1==TRUE)
subset(results, singular2==TRUE) #None

## AIsweep - is it different?
p1 <- ggplot(droplevels(subset(results, Trait %in% c("avfrtwt", "yldpp"))), 
             aes(addvar, addvar.ai, color = Year)) + geom_point() +
      facet_wrap(~Trait, scales = "free")
p1
#Right so AIsweep is not working - maybe in dwreml???
save(list = c("d.tmp", "s.ainv"), file = "4DWREML.RData")


## Now let's look at the genetic variances for the cumulative traits ----
p1 <- ggplot(droplevels(subset(results, !Trait %in% c("avfrtwt", "yldpp"))),
             aes(Year, genvar)) + geom_point() + 
             facet_wrap(~Trait, scales = "free")
p1
subset(results, Trait %in% "cavfrtwt")
unique(subset(d2, Trait %in% "cavfrtwt")$Year)
unique(subset(d2, Trait %in% "cyldpp")$Year)

#OK -so I have discovered that we need to add the cumulative avfrtwt and yldpp traits because _endMay is not for all years.


## Now let's look at the genetic variances for the cumulative traits ----
p1 <- ggplot(droplevels(subset(results, Trait %in% c("avfrtwt", "yldpp"))),
             aes(Week, genvar)) + geom_point() + 
  facet_wrap(Trait ~ Year, scales = "free", nrow = 2)
p1

p1 <- ggplot(droplevels(subset(results, Trait %in% c("avfrtwt", "yldpp"))),
             aes(genvar, tgenvar)) + geom_point() + 
  facet_wrap(Trait ~ Year, scales = "free", nrow = 2)
p1

p1 <- ggplot(droplevels(subset(results, Trait %in% c("avfrtwt", "yldpp"))),
             aes(x = Week)) + 
            geom_col(aes(y = tgenvar), fill = "grey80") + 
            geom_col(aes(y = addvar), fill = "steelblue") +
  facet_wrap(Trait ~ Year, scales = "free", nrow = 2) + 
  ylab("Total Genetic Variance") + 
  theme(axis.text.x = element_text(size = 6, angle = 45))
p1

ggsave(p1, file = "4-output/2026-12-24-Temperate-TotalvsAddGeneticVariance.png")

save.image(file = "3-RData/2026-12-24-Temperate-SingleMatrix-withAIsweep.RData")

hist(results$r2[results$r2 > 0])
hist(results$H2)

#####################
### END OF SCRIPT ###
#####################