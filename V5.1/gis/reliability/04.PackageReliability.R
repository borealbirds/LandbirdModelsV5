# ---
# Title: Packaging BCR model reliability layers
# Author: Elly Knight
# Date: April 2026
# ---

#NOTES################################

#PREAMBLE####

#1. Load packages----
library(sf)
library(tidyverse)
library(terra)

#2. Root file path----
root <- "G:/Shared drives/BAM_NationalModels5"

#3. Load study area template ----
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))

#4. Subunit polygons----
bcr.all <- read_sf(file.path(root, "gis", "Subregions_unbuffered.shp")) |> 
  st_transform(crs(template))

#5. Make a todo list ----
loop <- expand.grid(bcr = bcr.all$bcr, year=seq(1990, 2020, 5))

#PACKAGE############

#1. Set up loop ----
for(i in seq_len(nrow(loop))){
  
  bcr.i <- loop$bcr[i]
  year.i <- loop$year[i]
  
  #2. Get the bcr boundary ----
  bcr <- bcr.all |> 
    dplyr::filter(bcr==bcr.i)
  
  #3. Get the 3 layers ----
  extrap.i <- rast(file.path(root, "gis", "extrapolation_5.1", paste0(bcr.i, "_", year.i, ".tif")))
  train.i <- rast(file.path(root, "gis", "samplingdensity", "train", paste0(bcr.i, "_", year.i, ".tif")))
  test.i <- rast(file.path(root, "gis", "samplingdensity", "test", paste0(bcr.i, "_", year.i, ".tif")))
  
  #4. Calculate means ----
  extrap.mean <- mean(extrap.i)
  train.mean <- mean(train.i)
  test.mean <- mean(test.i)
  
  #5. Crop the study area template to the subunit extent ----
  template.i <- crop(template, vect(bcr), snap="out")

  #6. Stack, project, & tidy ----
  out <- c(extrap.mean, train.mean, test.mean) |> 
    project(template.i, method="bilinear") |> 
    mask(template.i) |> 
    mask(vect(bcr))

  stopifnot(same.crs(out, template))
  stopifnot(all(res(out) == res(template)))
  stopifnot(all(abs(origin(out) - origin(template)) < 0.0001))
  
  #7. Fix names ----
  names(out) <- c("extrapolation", "samplingdensity_train", "samplingdensity_test")
  
  #8. Make folder as needed ----
  if(!(file.exists(file.path(root, "output", "5.1", "11_packaged", "Sampling", bcr.i)))){
    dir.create(file.path(root, "output", "5.1", "11_packaged", "Sampling", bcr.i))
  }
  
  #9. Save
  writeRaster(out,
              file.path(root, "output", "5.1", "11_packaged", "Sampling", bcr.i, paste0(bcr.i, "_", year.i, ".tif")),
              overwrite=T,
              datatype="FLT4S",
              gdal=c("COMPRESS=DEFLATE"))
  
  cat(i, "  ")
  
}
