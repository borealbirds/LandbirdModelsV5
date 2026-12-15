# ---
# title: National Models 5.1 - make predictions
# author: Elly Knight
# created: March 5, 2024
# ---

#NOTES################################

# This script uses the model output from 06.Bootstrap.R to make spatial predictions for each bootstrap of each species by BCR combination.

# The script requires that "gis/predrasters/SubunitStacksV5.1.R" is run first to build template-aligned V5.1 stacks for each BCR and prediction year.

# The years for prediction can be set within this script.

# The script then builds a to-do list for the bootstrapped models and desired years of prediction and checks against the predictions that have already been run prior to building the to-do list so that it can be run multiple times.

# The output is a tif for each bootstrap of each species by BCR combination on the response scale (i.e., # of male birds per ha).

#PREAMBLE############################

#1. Load packages----
print("* Loading packages on master *")
library(tidyverse)
library(gbm)
library(parallel)
library(Matrix)
library(terra)
library(sf)

#2. Set prediction years ----
set_yr <- seq(1985, 2020, 5)

#3. Determine if testing and on local or cluster----
test <- FALSE
cc <- FALSE

#4. Set nodes for local vs cluster----
if(cc){ cores <- 32}
if(!cc | test){ cores <- 1}

#5. Create and register clusters----
print("* Creating clusters *")
print(table(cores))
cl <- makePSOCKcluster(cores, type="PSOCK")
length(clusterCall(cl, function() Sys.info()[c("nodename", "machine")]))

#6. Set root path----
print("* Setting root file path *")
if(cc){root <- "/scratch/ecknight/NationalModels"}
if(!cc){root <- "G:/Shared drives/BAM_NationalModels5"}

#7. Set temporary file path ----
temp.path <- file.path(root, "tempfiles", "5.1")
dir.create(temp.path, recursive=TRUE, showWarnings=FALSE)

#8. Load study area template ----
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))

#9. Load buffered subunit polygons ----
bcr.prediction <- read_sf(file.path(root, "Regions", "BAM_BCR_NationalModel_Buffered.shp")) |> 
  mutate(bcr = paste0(country, subUnit)) |> 
  st_transform(crs(template))

#10. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(gbm))
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(Matrix))
tmpcl <- clusterEvalQ(cl, library(terra))

#WRITE FUNCTION##########

brt_predict <- function(i){
  
  #1. Load bootstraps----
  trymod <- try(load(file=file.path(root, "output", "5.1", "06_bootstraps", spp.i, paste0(spp.i, "_", bcr.i, ".Rdata"))))
  if(inherits(trymod, "try-error")){ return(NULL) }
  
  #2. Get the model----
  b.i <- b.list[[i]]
  remove(b.list)
  
  #3. Load the raster stack----
  #Apparently faster than exporting, gets around requirement to wrap & unwrap
  stack <- try(rast(file.path(root, "gis", "stacks", "5.1", paste0(bcr.i, "_", year.i, ".tif"))))
  if(inherits(stack, "try-error")){ return(NULL) }

  #4. Reduce to just the required layers----
  #to save RAM
  stack.i <- try(stack[[b.i$var.names]])
  if(inherits(stack.i, "try-error")){ return(NULL)}
  rm(stack)

  #5. Set prediction file path ----
  #We write to a temp file because it is apparently most efficient and avoids having to wrap, plus it returns a list of file paths, which we can read in and save as a multiband raster
  #We use scratch on the cluster to avoid blowing out the RAM
  tf <- file.path(temp.path, paste0("pred_", spp.i, "_", bcr.i, "_", year.i, "_", i, ".tif"))

  #Remove any incomplete or stale prediction from a previous attempt
  if(file.exists(tf)){ file.remove(tf) }
  
  #6. Predict----
  pred.i <- try(terra::predict(model=b.i, object=stack.i, type="response", filename = tf, overwrite=TRUE), silent=TRUE)

  if(inherits(pred.i, "try-error") || !file.exists(tf)){ return(NULL) }
  
  #7. Return output
  return(tf)

}

tmpcl <- clusterExport(cl, c("brt_predict"))

#GET INVENTORY###############

#1. Set desired years----
years <- seq(1985, 2020, 5)

#2. Get list of models that are bootstrapped----
booted <- data.frame(path = list.files(file.path(root, "output", "5.1", "06_bootstraps"), pattern="*.Rdata", full.names=TRUE, recursive = TRUE),
                    file = list.files(file.path(root, "output", "5.1", "06_bootstraps"), pattern="*.Rdata", recursive = TRUE)) |> 
  separate(file, into=c("folder", "spp", "bcr", "file"), remove=FALSE)

#3. Create to do list----
todo <- booted |>
  dplyr::select(bcr, spp) |>
  expand_grid(year=years) |>
  arrange(spp, year, bcr)

#RUN MODELS#########

#1. Determine which are already done----
done <- data.frame(file = list.files(file.path(root, "output", "5.1", "07_predictions"), pattern="*.tif", recursive = TRUE)) |> 
  separate(file, into=c("folder", "spp", "bcr", "year", "file"), remove=FALSE) |>  
  mutate(year = as.numeric(year)) |> 
  dplyr::select(-folder, -file)

#2. Create final to do list----
if(nrow(done) > 0){
  
  loop <- todo |> 
    anti_join(done)

} else { loop <- todo }

loop <- loop |> 
  dplyr::filter(year %in% set_yr)

#For testing
if(test) {loop <- head(loop, 2)}

#3. Set up prediction loop ----
for(i in seq_len(nrow(loop))){
  
  #5. Get model settings ----
  bcr.i <- loop$bcr[i]
  spp.i <- loop$spp[i]
  year.i <- loop$year[i]
  
  #6. Export to cores ----
  print("* Loading function requirements on workers *")
  tmpcl <- clusterExport(cl, c("loop", "brt_predict", "bcr.i", "spp.i", "year.i", "cc", "root", "cores", "temp.path"))
  
  #7. Run the models ----
  print("* Making predictions *")
  if(test){boot.ids <- seq_len(cores)}
  if(!test){boot.ids <- seq_len(32)}

  expected.temp.files <- file.path(
    temp.path,
    paste0("pred_", spp.i, "_", bcr.i, "_", year.i, "_", boot.ids, ".tif")
  )
  file.remove(expected.temp.files[file.exists(expected.temp.files)])

  file.list <- parLapply(cl,
                        X=boot.ids,
                        fun=brt_predict)
  
  #8. Tidy up----
  gc()
  
  #9. Error handling ----
  failed <- vapply(file.list, is.null, logical(1))

  if(any(failed)){
    
    if(!(file.exists(file.path(root, "output", "5.1", "07_predictions", spp.i)))){
      dir.create(file.path(root, "output", "5.1", "07_predictions", spp.i))
    }
    
    write.csv(loop[i,], file=file.path(root, "output", "5.1", "07_predictions", spp.i, paste0(spp.i, "_", bcr.i, "_", year.i, "_fail.csv")), row.names = FALSE)

    file.remove(expected.temp.files[file.exists(expected.temp.files)])
    
  } else {
    
    #10. Read in the temp files and name----
    print("* Stacking predictions *")
    pred <- try(terra::rast(unlist(file.list, use.names=FALSE)), silent=TRUE)
    if(inherits(pred, "try-error") || nlyr(pred)!=length(file.list)){
      
      if(!(file.exists(file.path(root, "output", "5.1", "07_predictions", spp.i)))){
        dir.create(file.path(root, "output", "5.1", "07_predictions", spp.i))
      }
      
      write.csv(loop[i,], file=file.path(root, "output", "5.1", "07_predictions", spp.i, paste0(spp.i, "_", bcr.i, "_", year.i, "_fail2.csv")), row.names = FALSE)

      file.remove(expected.temp.files[file.exists(expected.temp.files)])
      
    } else {
      
      names(pred) <- paste0("b", seq_along(file.list))
      
#11. Crop the study area template to the subunit extent ----
      bcr.prediction.i <- bcr.prediction |> 
        dplyr::filter(bcr == bcr.i)
      stopifnot(nrow(bcr.prediction.i) == 1)
      template.i <- crop(template, vect(bcr.prediction.i), snap="out")

      #12. Confirm predictions are already on the study-area grid ----
      stopifnot(same.crs(pred, template.i))
      stopifnot(all(res(pred) == res(template.i)))
      stopifnot(all(abs(origin(pred) - origin(template.i)) < 0.0001))
      stopifnot(compareGeom(pred, template.i, lyrs=FALSE, stopOnError=FALSE))

      pred <- pred |>
        mask(template.i) |> 
        mask(vect(bcr.prediction.i))

      stopifnot(same.crs(pred, template))
      stopifnot(all(res(pred) == res(template)))
      stopifnot(all(abs(origin(pred) - origin(template)) < 0.0001))

      #13. Save model----
      print("* Saving predictions *")
      if(!(file.exists(file.path(root, "output", "5.1", "07_predictions", spp.i)))){
        dir.create(file.path(root, "output", "5.1", "07_predictions", spp.i))
      }
      
      terra::writeRaster(pred, file=file.path(root, "output", "5.1", "07_predictions", spp.i, paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")),
                         overwrite=TRUE,
                         datatype="FLT4S",
                         gdal=c("COMPRESS=DEFLATE"))

      file.remove(expected.temp.files[file.exists(expected.temp.files)])
      
    }
  }
}

#CONCLUDE####

#1. Close clusters----
print("* Shutting down clusters *")
stopCluster(cl)

if(cc){ q() }

