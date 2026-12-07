#-----------------------------------
#  Create zero predictions for raster mosaicking
#  Author: Elly Knight
#  Created: September 2024
#-----------------------------------

#NOTES###########

#This code produces a layer of zero bird density for each BCR modelling area that is used to supplement the actual model predictions in `08.MosaicPredictions.R` for subunits that aren't modelled for a particular species.

#All outputs are aligned to the common ESRI:102001 study area template.

#PREAMBLE##########

#1. Load packages ----
library(tidyverse)
library(terra)
library(sf)

#2. Set file paths ----
root <- "G:/Shared drives/BAM_NationalModels5"

#3. Load study area template ----
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))

#4. Read in buffered and merged region shapefile----
bcr <- read_sf(file.path(root, "Regions", "BAM_BCR_NationalModel_Buffered.shp")) |> 
  mutate(bcr = paste0(country, subUnit)) |> 
  st_transform(crs(template))

#5. Read in mosaic region shapefile----
regions <- read_sf(file.path(root, "gis", "Subregions_Mosaics_EPSG3978.shp")) |> 
  dplyr::filter(bcr %in% c("Canada", "Alaska", "Lower48")) |> 
  st_transform(crs(template))

#ZERO PREDICTIONS - BCRS#####

#1. Set up loop----
for(i in 1:nrow(bcr)){
  
  #2. Get the BCR polygon----
  bcr.i <- bcr[i,]
  
  #3. Crop the study area template----
  zero.i <- template |> 
    crop(vect(bcr.i), snap="out") |> 
    mask(vect(bcr.i))
  
  #4. Convert numbers to 0s-----
  zero.i <- zero.i * 0
  
  #5. Check output grid----
  stopifnot(same.crs(zero.i, template))
  stopifnot(all(res(zero.i) == res(template)))
  stopifnot(all(abs(origin(zero.i) - origin(template)) < 0.0001))
  
  #6. Save----
  terra::writeRaster(zero.i,
                     file.path(root, "gis", "zeros", paste0(bcr.i$bcr, ".tif")),
                     overwrite=TRUE,
                     datatype="INT1U",
                     NAflag=255,
                     gdal=c("COMPRESS=DEFLATE"))
  
  cat("Finished", i, "of", nrow(bcr), "BCRs\n")
  
}

#ZERO PREDICTIONS - MOSAICS#####

#1. Set up loop----
for(i in 1:nrow(regions)){
  
  #2. Get the mosaic polygon----
  region.i <- regions[i,]
  
  #3. Crop the study area template----
  zero.i <- template |> 
    crop(vect(region.i), snap="out") |> 
    mask(vect(region.i))
  
  #4. Convert numbers to 0s-----
  zero.i <- zero.i * 0
  
  #5. Check output grid----
  stopifnot(same.crs(zero.i, template))
  stopifnot(all(res(zero.i) == res(template)))
  stopifnot(all(abs(origin(zero.i) - origin(template)) < 0.0001))
  
  #6. Save----
  terra::writeRaster(zero.i,
                     file.path(root, "gis", "zeros", paste0(region.i$bcr, ".tif")),
                     overwrite=TRUE,
                     datatype="INT1U",
                     NAflag=255,
                     gdal=c("COMPRESS=DEFLATE"))
  
  cat("Finished", i, "of", nrow(regions), "mosaic regions\n")
  
}
