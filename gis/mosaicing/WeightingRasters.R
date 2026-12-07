#-----------------------------------
#  Produce weighting rasters for
#  Prediction Mosaicking function
#  Author: Anna Drake, edited by Elly Knight
#  Created: April 2024
#-----------------------------------

#NOTES###########

# This code produces 3 outputs: 
# 1 & 2. A scored raster of BCR overlap for US and Canada + a shapefile of overlap zones 
# 3. Distance-weighting rasters for every BCR (decreasing weight toward edge)
# These outputs are generic and are used within species-prediction mosaic code 
# Distance weighting uses approach by Dominic Roye (dominicroye.github.io)
# All raster outputs are aligned to the common ESRI:102001 study area template.
# Note: use latest version of Terra. terra::mosaic function has bug between 7-29 & 7-39 (https://github.com/rspatial/terra/issues/1262)

#PREAMBLE##########

#1. Load packages ----
library(sf)
library(tidyverse)
library(terra)

#2. Set file paths ----
root <- "G:/Shared drives/BAM_NationalModels5"

#3. Load study area template ----
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))

#4. Read in buffered and merged region shapefile----
bcr <- read_sf(file.path(root, "Regions", "BAM_BCR_NationalModel_Buffered.shp")) |> 
  mutate(bcr = paste0(country, subUnit)) |> 
  st_transform(crs(template))

#OVERLAP#######

#1. Set up BCR loop----
overlap <- list()
for (i in 1:nrow(bcr)) {
  
  #2. Get the BCR shapefile----
  bcr.i <- bcr[i,]
  
  #3. Crop the study area template----
  template.i <- crop(template, vect(bcr.i), snap="out")
  
  #4. Make it a raster----
  overlap[[i]] <- template.i |> 
    mask(vect(bcr.i))
  
}

#5. Mosaic----
# == amount of prediction layer overlap
overlap_sum <- sprc(overlap) |> 
  mosaic(fun="sum")  

#6. Save----
writeRaster(overlap_sum,
            file.path(root, "gis", "ModelOverlap.tif"),
            overwrite=TRUE,
            datatype="INT1U",
            NAflag=255,
            gdal=c("COMPRESS=DEFLATE"))

#DISTANCE TO EDGE######

#1. Set up loop for BCR buffering----
for(i in 1:nrow(bcr)){
  
  #2. Get the BCR shapefile----
  bcr.i <- bcr[i,]
  
  #3. Crop the study area template----
  template.i <- template |> 
    crop(vect(bcr.i), snap="out") |> 
    mask(vect(bcr.i))
  
  #4. Aggregate the template to 10 km for distance calculations----
  template.10 <- aggregate(template.i, fact=10, fun="mean", na.rm=TRUE)
  
  #5. Make fishnet----
  #(10km2 to speed processing - could make this finer)
  grid <- as.points(template.10, na.rm=TRUE) |> 
    st_as_sf()
  
  #6. Polygon -> line----
  bcr.line <- st_boundary(bcr.i)
  
  #7. Get distance from the edge for each point----
  dist <- st_distance(bcr.line, grid)
  
  #8. Add distance as proportion of max distance----
  grid$dist <- as.vector(dist)/as.vector(max(dist))
  
  #9. Rasterize + match template----
  dist_raster <- rasterize(vect(grid), template.10, "dist", fun="mean") |> 
    resample(template.i, method="bilinear") |> 
    mask(template.i)
  
  stopifnot(same.crs(dist_raster, template))
  stopifnot(all(res(dist_raster) == res(template)))
  stopifnot(all(abs(origin(dist_raster) - origin(template)) < 0.0001))
  
  #10. Save----
  writeRaster(dist_raster,
              file.path(root, "gis", "edgeweights", paste0(bcr.i$bcr, ".tif")),
              overwrite=TRUE,
              datatype="FLT4S",
              gdal=c("COMPRESS=DEFLATE"))
  
  cat("Finished", i, "of", nrow(bcr), "BCRs \n")
  
}

#11. Check it----
check <- list.files(file.path(root, "gis", "edgeweights"),
                    pattern="*.tif",
                    full.names=TRUE) |> 
  lapply(rast) |> 
  sprc() |> 
  mosaic(fun="sum")
plot(check)

###################### END OF CODE #####################################
