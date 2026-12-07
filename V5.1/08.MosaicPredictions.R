# ---
# Title: Mosaicking prediction rasters by bootstrap with extrapolation mask & border blend
# Author: Anna Drake, adapted by Elly Knight
# Date: March 2024
# ---

#NOTES################################

# Extrapolation analysis is run for each species-BCR-bootstrap. Because of time-varying prediction rasters (e.g. biomass variables), year needs to be specified as well.

#------------------------------------------------
# This code does the following:
# 1) Identify which of these areas have alternate prediction layers that are
# *not* extrapolated (originating from the buffer predictions of neighbouring BCRs)
# 2) Where a better option exists, clip out the extrapolated areas at the BCR level
# 3) Where no better option exists retain these areas - for non-overlapping areas this will be the extrapolation of 1 model, for overlap areas where all models have no non-extrapolated data, it will be the weighted average output
# 4) Mosaic and output species-and-year-specific region-wide "Extrapolated area" raster that shows areas where the only option was to retain extrapolated predictions
# 5) Mosaic and output the species-specific region-wide predictions using distance weighting to blend BCR predictions and using the clipping from (3) to retain only non-extrapolated predictions in overlap zones that have multiple outputs

# --------------------
# This code requires:
# 1) Downloading the "dsmextra" package from https://github.com/densitymodelling/dsmextra
# 2) USA/CAN BCR overlap rasters and individual BCR weighting rasters produced
# in "gis/WeightingRasters.R"
# 3) Zeroed BCR subunit predictions tifs produced in "gis/ZeroPredictions.R"
# -------------------

# This script collects a list of prediction model objects that will not load and deletes them at the end of the script. The prediction script will need to be rerun for those files.

#PREAMBLE####

#1. Load packages --------
print("* Loading packages on master *")
library(sf)
library(tidyverse)
library(terra)
library(parallel)

#2. Determine if testing and on local or cluster----
cc <- FALSE

#3. Set nodes for local vs cluster----
if (cc) {
  cores <- 24
}
if (!cc) {
  cores <- 2
} #can't run on more than 1 local core without swamping RAM

#4. Create and register clusters----
print("* Creating clusters *")
print(table(cores))
cl <- makePSOCKcluster(cores, type = "PSOCK")
length(clusterCall(cl, function() Sys.info()[c("nodename", "machine")]))

#5. Set root path----
print("* Setting root file path *")
if (cc) {
  root <- "/scratch/ecknight/NationalModels"
}
if (!cc) {
  root <- "G:/Shared drives/BAM_NationalModels5"
}

#6. Load study area template ----
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))
template.crs <- crs(template)
template.res <- res(template)
template.origin <- origin(template)

#8. Data package----
load(file.path(root, "data", "04_NM5.1_data_stratify.Rdata"))
rm(offsets, cov, bcrlist, visit, bird)

#9. BCR perimeter ----
bcr <- read_sf(file.path(root, "gis", "Subregions_unbuffered.shp"))

#10. Alaska cropping ----
akbox <- st_as_sfc(st_bbox(
  c(xmin = -3693930, ymin = 2187083, xmax = -1617275, ymax = 4562389),
  crs = st_crs(bcr)
))

#10. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(sf))
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(terra))

#WRITE FUNCTION##########

#1. Set up----
brt_mosaic <- function(i) {
  
  #2. Loop settings----
  spp.i <- loop$spp[i]
  year.i <- loop$year[i]
  country.i <- loop$country[i]

  #3. Loop file lists----
  predicted.i <- dplyr::filter(predicted, spp == spp.i, year == year.i)

  #4. Determine required blank predictions for unmodelled BCRs----
  zeros.i <- zeros |>
    anti_join(predicted.i)

  #5. Add zero files to available files----
  all.i <- predicted.i |>
    dplyr::select(-file.pred) |>
    mutate(
      path.extrap = file.path(
        root,
        "gis",
        "extrapolation",
        paste0(bcr, "_", year.i, ".tif")
      )
    ) |>
    rbind(
      zeros.i |>
        rename(path.pred = path.zero) |>
        mutate(path.extrap = path.pred, spp = spp.i, year = year.i)
    )

  #filter to the right list for country
  if (country.i == "Canada") {
    loop.i <- all.i |>
      dplyr::filter(str_sub(bcr, 1, 3) == "can")
  }

  if (country.i == "Alaska") {
    loop.i <- all.i |>
      dplyr::filter(bcr %in% c("usa41423", "usa2", "usa40", "usa43", "usa5"))
  }

  if (country.i == "Lower48") {
    loop.i <- all.i |>
      dplyr::filter(
        bcr %in%
          c(
            "usa5",
            "usa9",
            "usa10",
            "usa11",
            "usa12",
            "usa13",
            "usa14",
            "usa23",
            "usa28"
          )
      )
  }

  #6. Set up bcr loop to correct rasters----
  SppStack <- list() #hold the species prediction rasters
  MosaicStack <- list() #hold the weighting rasters
  for (j in c(1:nrow(loop.i))) {
    
    #7. Get the edge weighting raster----
    w <- rast(file.path(
      root,
      "gis",
      "edgeweights",
      paste0(loop.i$bcr[j], ".tif")
    ))

    #8. Read in the prediction----
    p <- try(rast(loop.i$path.pred[j]))

    if (inherits(p, "try-error")) {
      break
    }

    #Check prediction and weighting raster geometry
    if(!compareGeom(p, w, lyrs=FALSE, stopOnError=FALSE)){
      stop(paste0("Prediction and edge weighting rasters do not match for ", loop.i$bcr[j]))
    }

    #Crop BCR 5 to south or north
    if (loop.i$bcr[j] == "usa5" & country.i == "Alaska") {
      akbox.i <- project(vect(akbox), crs(p))
      p <- crop(p, akbox.i)
      w <- crop(w, akbox.i)
    }
    if (loop.i$bcr[j] == "usa5" & country.i == "Lower48") {
      akbox.i <- project(vect(akbox), crs(p))
      p <- mask(p, akbox.i, inverse = TRUE)
      w <- mask(w, akbox.i, inverse = TRUE)
    }

    if(!compareGeom(p, w, lyrs=FALSE, stopOnError=FALSE)){
      stop(paste0("Cropped prediction and edge weighting rasters do not match for ", loop.i$bcr[j]))
    }

    #Add to the list for division
    MosaicStack[[j]] <- w

    #9. Weight the prediction----
    SppStack[[j]] <- p * w #apply weighting to the predictions

    cat(j, "  ")
  }

  #10. Skip to next if there were corrupt files----
  if (inherits(p, "try-error")) {
    return(NULL)
  }

  #11. Sum the two stacks----
  CANwideW <- MosaicStack |>
    sprc() |>
    mosaic(fun = "sum") #sum weighting (divisor)

  CANwideSp <- SppStack |>
    sprc() |>
    mosaic(fun = "sum") # sum weighted predictions
  rm(SppStack, MosaicStack)

  #12. Correct the weighting ----
  FinalOut <- CANwideSp / (CANwideW)
  rm(CANwideW, CANwideSp)

  stopifnot(same.crs(FinalOut, template.crs))
  stopifnot(all(res(FinalOut) == template.res))
  stopifnot(all(abs(origin(FinalOut) - template.origin) < 0.0001))

  #14. Save-----
  if (
    !(file.exists(file.path(root, "output", "5.1", "08_mosaics", country.i, spp.i)))
  ) {
    dir.create(file.path(root, "output", "5.1", "08_mosaics", country.i, spp.i))
  }

  path <- file.path(
    root,
    "output", "5.1",
    "08_mosaics",
    country.i,
    spp.i,
    paste0(spp.i, "_", year.i, ".tif")
  )

  writeRaster(
    FinalOut,
    path,
    overwrite = T,
    datatype = "FLT4S",
    gdal = c("COMPRESS=DEFLATE")
  )

  rm(FinalOut)
  gc()

  return(path)
}

#INVENTORY####

#1. Get list of predictions----
#remove SOGR in BCR10
predicted <- data.frame(
  file.pred = list.files(
    file.path(root, "output", "5.1", "07_predictions"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(
    file.pred,
    into = c("folder", "spp", "bcr", "year", "file"),
    remove = FALSE
  ) |>
  mutate(
    year = as.numeric(year),
    path.pred = file.path(root, "output", "5.1", "07_predictions", file.pred)
  ) |>
  dplyr::select(-folder, -file) |> 
  dplyr::filter(!(spp=="SOGR" & bcr %in% c("can10")))

#2. Get list of mosaics completed----
mosaiced <- data.frame(
  file.mosaic = list.files(
    file.path(root, "output", "5.1", "08_mosaics"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(
    file.mosaic,
    into = c("country", "sppfolder", "spp", "year", "filetype"),
    remove = FALSE
  ) |>
  mutate(
    path.mosaic = file.path(root, "output", "5.1", "08_mosaics", file.mosaic),
    year = as.numeric(year)
  )

#3. Make the to-do list----
todo <- birdlist |>
  pivot_longer(-bcr, names_to = "spp", values_to = "use") |>
  dplyr::filter(use == TRUE,
                !(spp=="SOGR" & bcr %in% c("can10"))) |>
  mutate(
    Canada = ifelse(str_sub(bcr, 1, 3) == "can", 1, 0),
    Alaska = ifelse(
      bcr %in% c("usa41423", "usa2", "usa40", "usa43", "usa5"),
      1,
      0
    ),
    Lower48 = ifelse(
      bcr %in%
        c("usa5", "usa9", "usa10", "usa11", "usa12", "usa13", "usa14", "usa23", "usa28"),
      1,
      0
    )
  ) |>
  pivot_longer(Canada:Lower48, names_to = "country", values_to = "use2") |>
  dplyr::filter(use2 == 1) |>
  expand_grid(year = seq(1985, 2020, 5)) |>
  dplyr::select(-use, -use2)

#4. Remove spp*boot*year combinations that don't have all BCRs----
loop <- left_join(todo, predicted) |>
  mutate(na = ifelse(is.na(path.pred), 1, 0)) |>
  group_by(country, spp, year) |>
  summarize(nas = sum(na)) |>
  ungroup() |>
  dplyr::filter(nas == 0) |>
  anti_join(mosaiced) |>
  arrange(-year) |>
  dplyr::filter(year > 1985, !is.na(country))

#5. Get the full list of zeroed bcr raster----
zeros <- data.frame(
  path.zero = list.files(file.path(root, "gis", "zeros"), pattern="*.tif", full.names = TRUE),
  file.zero = list.files(file.path(root, "gis", "zeros"), pattern="*.tif")
) |>
  separate(file.zero, into = c("bcr", "tif")) |>
  dplyr::select(path.zero, bcr)

#6. Shut down if nothing left to do----
if(nrow(loop)==0){
  print("* Shutting down clusters *")
  stopCluster(cl)
  
  if(cc){ q() }
}

#MOSAIC####

#1. Export objects to clusters----
tmpcl <- clusterExport(
  cl,
  c("loop", "zeros", "predicted", "bcr", "brt_mosaic", "root", "akbox",
    "template.crs", "template.res", "template.origin")
)

#3. Run BRT function in parallel----
print("* Mosaicing predictions *")
mosaics <- parLapply(cl, X = 1:nrow(loop), fun = brt_mosaic)

#CONCLUDE####

#1. Close clusters----
print("* Shutting down clusters *")
stopCluster(cl)

if(cc){ q() }
