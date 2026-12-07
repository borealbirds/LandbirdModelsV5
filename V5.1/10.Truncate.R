# ---
# title: National Models 5.1 - truncate predictions
# author: Elly Knight
# created: June 4, 2026
# ---

#NOTES################################

# This script tidies up predictions to remove extreme values and overprediction via four steps.

# 1) Truncation of extreme values. This is a two-stage trunation using 1) species-specific densities based on the counts in the raw data using the output of gis/packaging/TruncationValues.R, and 2) a 99.9% quantile.

# 2) Range limitation is done using the output of `gis/packaging/RangeLimitation.R`

# 3) The data limit based on the output of 'gis/packaging/DataExtent.R'

# 4) Each averaged raster is also masked by water bodies, given that we are modelling landbirds.

# All raster inputs are aligned to the common ESRI:102001 study area template before this script is run.

#PREAMBLE############################

#1. Load packages----
print("* Loading packages on master *")
library(tidyverse)
library(terra)
library(sf)
library(parallel)

#2. Determine if on local or cluster----
cc <- FALSE

#3. Set nodes for local vs cluster----
if(cc){ cores <- 32}
if(!cc){ cores <- 6}

#4. Create and register clusters----
print("* Creating clusters *")
print(table(cores))
cl <- makePSOCKcluster(cores, type="PSOCK")
length(clusterCall(cl, function() Sys.info()[c("nodename", "machine")]))

#5. Set root path----
print("* Setting root file path *")
if(cc){root <- "/scratch/ecknight/NationalModels"}
if(!cc){root <- "G:/Shared drives/BAM_NationalModels5"}

#6. Set aligned raster paths ----
template.path <- file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif")
water.ca.path <- file.path(root, "gis", "WaterMask_Canada.tif")
water.us.path <- file.path(root, "gis", "WaterMask_US.tif")
limit.path <- file.path(root, "gis", "DataLimitationsMask.tif")

#7. Load study area template ----
template.check <- rast(template.path)

#8. Subunit polygons----
print("* Getting bcrs *")
bcr.country <- read_sf(file.path(root, "gis", "Subregions_Mosaics_EPSG3978.shp")) |> 
  st_transform(crs(template.check))

#9. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(sf))
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(terra))

#10. Truncation values ----
load(file.path(root, "data", "SpeciesPredictionTruncationValues_NM5.1.Rdata"))

#FUNCTION###########

#1. Set up the loop----
brt_truncate <- function(i){
  
  spp.i <- loop$spp[i]
  year.i <- loop$year[i]
  bcr.i <- loop$bcr[i]
  
  #2. Get the BCR boundary & correct water mask ----
  sf.i <- bcr.country |> 
    dplyr::filter(bcr==bcr.i)
  
  if(bcr.i=="Canada" | str_sub(bcr.i, 1, 3)=="can"){
    water <- water_ca
  } else {water <- water_us}
  
  #3. Get list of predictions, extrapolations, sampling layers----
  if(!bcr.i %in% c("Canada", "Alaska", "Lower48")){
    
    files.i <- sampled |> 
      dplyr::filter(spp==spp.i,
                    year==year.i,
                    bcr==bcr.i) |> 
      rename(samplepath = path) |> 
      mutate(predpath = file.path(root, "output", "5.1", "07_predictions", spp,
                                  paste0(spp, "_", bcr.i, "_", year, ".tif")))
    
  } else {
    
    files.i <- sampled |> 
      dplyr::filter(spp==spp.i,
                    year==year.i,
                    bcr==bcr.i) |> 
      rename(samplepath = path) |> 
      mutate(predpath = file.path(root, "output", "5.1", "08_mosaics", bcr.i, spp,
                                  paste0(spp, "_", year, ".tif")))
    
  }
  
  #4. Read in the predictions----
  rast.i <- try(rast(files.i$predpath))
  
  if(inherits(rast.i, "try-error")){return(NULL)}

  stopifnot(same.crs(rast.i, template))
  stopifnot(all(res(rast.i) == res(template)))
  stopifnot(all(abs(origin(rast.i) - origin(template)) < 0.0001))
  
  #5. Truncate by density quantile ----
  
  #Get truncation values
  qsp <- q.out[q.out$spp==spp.i,]$densmax
  
  #truncate
  truncate.i <- clamp(rast.i, upper = qsp, values=TRUE)
  rm(rast.i)
  
  #6. Secondary upper truncation ----
  
  #take the mean first to get a global value
  mn.i <- app(truncate.i, mean, na.rm=TRUE)
  
  q99 <- global(mn.i, quantile, probs=0.999, na.rm=TRUE)[1,1]
  if(is.na(q99)){return(NULL)}
  
  truncate2.i <- clamp(truncate.i, upper=q99, values=TRUE)
  rm(truncate.i)
  
  #7. Mask outside range----
  range.i <- rast(file.path(root, "gis", "ranges", paste0(spp.i, ".tif")))

  stopifnot(same.crs(range.i, template))
  stopifnot(all(res(range.i) == res(template)))
  stopifnot(all(abs(origin(range.i) - origin(template)) < 0.0001))

  range.i <- range.i |> 
    crop(truncate2.i) |> 
    extend(truncate2.i)

  stopifnot(compareGeom(range.i, truncate2.i, lyrs=FALSE, stopOnError=FALSE))
  
  mask.i <- truncate2.i * range.i
  mask.i[is.na(mask.i)] <- 0
  rm(range.i, truncate2.i)
  
  #8. Crop to subunit ----
  out.i <- mask.i |> 
    crop(vect(sf.i), mask=TRUE)
  rm(mask.i)

  #9. Crop aligned masks to output extent ----
  limit.i <- crop(limit, out.i)
  water.i <- crop(water, out.i)

  #10. Mask by water and NA layer ----
  out.i <- out.i |> 
    mask(limit.i) |> 
    mask(water.i, inverse=TRUE)

  stopifnot(same.crs(out.i, template))
  stopifnot(all(res(out.i) == res(template)))
  stopifnot(all(abs(origin(out.i) - origin(template)) < 0.0001))
  
  #11. Add some attributes----
  attr(out.i, "species") <- spp.i
  attr(out.i, "subunit") <- bcr.i
  attr(out.i, "year") <- year.i
  
  #12. Make folders as needed-----
  if(!(file.exists(file.path(root, "output", "5.1", "10_truncated", spp.i)))){
    dir.create(file.path(root, "output", "5.1", "10_truncated", spp.i))
  }
  
  if(!(file.exists(file.path(root, "output", "5.1", "10_truncated", spp.i, bcr.i)))){
    dir.create(file.path(root, "output", "5.1", "10_truncated", spp.i, bcr.i))
  }
  
  #13. Save----
  writeRaster(out.i,
              filename = file.path(root, "output", "5.1", "10_truncated", spp.i, bcr.i, paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")),
              overwrite=TRUE,
              datatype="FLT4S",
              gdal=c("COMPRESS=DEFLATE"))
  
}

#INVENTORY#########

#1. Get the list of sampling layers----
#remove 1985 - we're not providing those predictions
sampled <- data.frame(file = list.files(file.path(root, "output", "5.1", "09_sampling"), pattern="*.tif", recursive = TRUE)) |>
  separate(file, into=c("spf", "spp", "bcr", "year", "filetype"), remove=FALSE) |>
  mutate(year = as.numeric(year),
         path = file.path(root, "output", "5.1", "09_sampling", file)) |>
  dplyr::filter(year!=1985) |>
  dplyr::select(-filetype, -file, -spf)

#2. Check which have been run----
done <- data.frame(file = list.files(file.path(root, "output", "5.1", "10_truncated"), pattern="*.tif", recursive=TRUE))  |> 
  separate(file, into=c("sppfolder", "bcrfolder", "spp", "bcr", "year", "filetype"), remove=FALSE) |> 
  mutate(year = as.numeric(year)) |> 
  dplyr::select(-filetype)

#3. Make the todo list----
#remove species that we are omitting for now
loop <- sampled |> 
  anti_join(done) |> 
  arrange(-year, spp, bcr)

#4. Shut down if nothing left to do----
if(nrow(loop)==0){
  print("* Shutting down clusters *")
  stopCluster(cl)
  
  if(cc){ q() }
}

#PACKAGE########

#1. Export objects to clusters----
tmpcl <- clusterExport(cl, c("loop", "sampled", "bcr.country", "root", "q.out",
                             "template.path", "water.ca.path", "water.us.path", "limit.path"))

#2. Load aligned rasters on workers ----
tmpcl <- clusterEvalQ(cl, {
  template <- rast(template.path)
  water_ca <- rast(water.ca.path)
  water_us <- rast(water.us.path)
  limit <- rast(limit.path)
})

#3. Run BRT function in parallel----
print("* Truncating *")
truncated <- parLapply(cl,
                      X=1:nrow(loop),
                      fun=brt_truncate)

#CONCLUDE####

#1. Close clusters----
print("* Shutting down clusters *")
stopCluster(cl)

if(cc){ q() }
