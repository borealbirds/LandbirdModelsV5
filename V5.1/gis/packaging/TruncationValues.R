###############################################
# title: "Truncation values"
# author: Elly Knight
# date: March 13, 2026
##################################################

#This code estimates species-specific upper truncation values for the final raster packaging. The maximum density we would expect is calculated from the raw data, and all predicted values above this are truncated to that value.

#PREAMBLE############################

#1. Load packages----
library(tidyverse) #basic data wrangling

#2. Set root path for data on google drive----
root <- "G:/Shared drives/BAM_NationalModels5"

#3. Load dataset ----
load(file.path(root, "data", "04_NM5.1_data_stratify.Rdata"))

#4. Load corrections ----
load(file.path(root, "data", "02_NM5.1_corrections.Rdata"))

#5. Get species list ----
spp <- colnames(birdlist |> dplyr::select(-bcr))

#GET UPPER TRUNCATION VALUES #########

#1. Some wrangling ----
bird.all <- as.data.frame(as.matrix(bird)) |> 
  rownames_to_column("id") |> 
  mutate(id = as.integer(id)) |> 
  pivot_longer(ALFL:YTVI, names_to="spp", values_to="count") 

corr.all <- corrections |> 
  pivot_longer(ALFL:YTVI, names_to="spp", values_to="correction") 

all <- inner_join(bird.all, corr.all) |> 
  left_join(visit |> 
              dplyr::select(id, location, year))

#2. Set up loop ----
q.out <- data.frame()
for(i in 1:length(spp)){
  
  #3. Get the species
  spp.i <- spp[i]
  
  all.i <- all |> 
    dplyr::filter(spp==spp.i)
  
  #4. Get species max count filter ----
  countmax <- stats::quantile(all.i$count, probs = 0.99, na.rm = TRUE)
  if(countmax==0){
    countmax <- stats::quantile(all.i$count, probs = 0.995, na.rm = TRUE)
  }
  if(countmax==0){
    countmax <- stats::quantile(all.i$count, probs = 0.999, na.rm = TRUE)
  }
  if(countmax==0){
    countmax <- stats::quantile(all.i$count, probs = 0.9999, na.rm = TRUE)
  }
  
  #5. Truncate counts & calculate density ----
  dat.i <- all.i |> 
    mutate(count = ifelse(count > countmax, countmax, count),
           density = count/correction)

  #6. Get species-specific truncation count ----
  #use varying qs depending on spp
  densmax.i <- stats::quantile(dat.i$density, probs = 0.99, na.rm = TRUE)
  thresh.i = 0.99
  if(densmax.i==0){
    densmax.i <- stats::quantile(dat.i$density, probs = 0.995, na.rm = TRUE)
    thresh.i = 0.995
  }
  if(densmax.i==0){
    densmax.i <- stats::quantile(dat.i$density, probs = 0.999, na.rm = TRUE)
    thresh.i = 0.999
  }
  if(densmax.i==0){
    densmax.i <- stats::quantile(dat.i$density, probs = 0.9995, na.rm = TRUE)
    thresh.i = 0.9995
  }
  if(densmax.i==0){
    densmax.i <- stats::quantile(dat.i$density, probs = 0.9999, na.rm = TRUE)
    thresh.i = 0.9999
  }
  
  #7. Output ----
  q.out <- rbind(data.frame(spp = spp.i,
                            thresh = thresh.i,
                            countmax = countmax,
                            densmax = densmax.i),
                 q.out)
  
  cat(i, " ")
  
}

#SAVE#########

#1. Save ----
save(q.out, file = file.path(root, "data", "SpeciesPredictionTruncationValues_NM5.1.Rdata"))
