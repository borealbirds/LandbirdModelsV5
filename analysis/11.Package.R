# ---
# title: National Models 5.0 - package predictions
# author: Elly Knight
# created: April 29, 2024
# ---

#NOTES################################

# This script calculates means and standard deviation across bootstraps of model predictions, limits the predictions by range limits calculated from the dataset, and packages with the sampling distance layer.

# Means and ses are calculated for two extents:
#1. Subunit: this the output of `07.Predict.R`
#2. Mosaic: this is the output of `08.MosaicPredictions.R`

# We communicate model prediction variance via standard deviation instead of coefficient of variation or confidence intervals for several reasons: 1) we only want to provide one raster band within the stack for starage size and download efficiency, 2) while CV is better for visualizing variance, it does not have interpretable units, and so SE was prioritized as the better option after conversation with data users. R functions will be made available in the BAMexploreR package to derive CV and CIs from the SE band. CIs from the SE band will be approximations that in some cases may overestimate the lower CI due to a nonnormal distribution of bootstraps, but this is uncommon and is preferred to storing CI rasters.

# Products are stacked, attributed, and saved in a hierarchical structure that is accessed by the BAMExploreR package. Do not change this file structure or the attribution approach for future versions.

# Products from 1985 are excluded from mosaicing (and other scripts) for 3 reasons: 1) There are very few sampling points in the dataset prior to 1993, the 1985 SCANFI products used for prediction are less reliable, 3) there are very few covariate layers that are available for those years of prediction

#PREAMBLE############################

#1. Load packages----
print("* Loading packages on master *")
library(tidyverse)
library(terra)
library(sf)
library(parallel)

#2. Determine if on local or cluster----
cc <- TRUE

#3. Set nodes for local vs cluster----
if (cc) {
  cores <- 32
}
if (!cc) {
  cores <- 2
}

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

#6. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(sf))
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(terra))

#FUNCTION###########

#1. Set up the loop----
brt_package <- function(i) {
  spp.i <- loop$spp[i]
  year.i <- loop$year[i]
  bcr.i <- loop$bcr[i]

  prediction.path <- file.path(
    root,
    "output",
    "5.0",
    "10_truncated",
    spp.i,
    bcr.i,
    paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")
  )

  sampling.path <- file.path(
    root,
    "output",
    "5.0",
    "09_sampling",
    spp.i,
    paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")
  )

  #4. Read in the predictions----
  rast.i <- try(rast(prediction.path), silent = TRUE)

  if (inherits(rast.i, "try-error")) {
    return(list(
      status = "READ_PREDICTION_FAILED",
      spp = spp.i,
      bcr = bcr.i,
      year = year.i,
      path = prediction.path,
      message = as.character(rast.i)
    ))
  }

  #6. Calculate mean----
  mn.i <- app(rast.i, mean, na.rm = TRUE)

  #8. Calculate sd----
  sd.i <- app(rast.i, sd, na.rm = TRUE)

  #12. Read in the sampling distance layers----
  sample.i <- try(rast(sampling.path), silent = TRUE)

  if (inherits(sample.i, "try-error")) {
    return(list(
      status = "READ_SAMPLING_FAILED",
      spp = spp.i,
      bcr = bcr.i,
      year = year.i,
      path = sampling.path,
      message = as.character(sample.i)
    ))
  }

  #13. Calculate mean sampling distance----
  samplemn.i <- app(sample.i, mean, na.rm = TRUE)
  samplemn.i[is.nan(samplemn.i)] <- NA_real_

  #Project the existing sampling layer directly to the prediction grid
  samplemn.i <- try(
    project(samplemn.i, mn.i, method = "bilinear") |>
      mask(mn.i),
    silent = TRUE
  )

  if (inherits(samplemn.i, "try-error")) {
    return(list(
      status = "PROJECT_SAMPLING_FAILED",
      spp = spp.i,
      bcr = bcr.i,
      year = year.i,
      path = sampling.path,
      message = as.character(samplemn.i)
    ))
  }

  stopifnot(compareGeom(samplemn.i, mn.i, lyrs = FALSE, stopOnError = FALSE))

  #14. Stack again ----
  out.i <- c(mn.i, sd.i, samplemn.i)
  names(out.i) <- c("mean", "standard_deviation", "detection_distance")

  #16. Add some attributes----
  attr(out.i, "species") <- spp.i
  attr(out.i, "subunit") <- bcr.i
  attr(out.i, "year") <- year.i

  #17. Make folders as needed-----
  output.dir <- file.path(root, "output", "5.0", "11_packaged", spp.i, bcr.i)
  dir.create(output.dir, recursive = TRUE, showWarnings = FALSE)

  output.path <- file.path(
    output.dir,
    paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")
  )

  #1.8 Save----
  writeRaster(
    out.i,
    filename = output.path,
    overwrite = TRUE,
    datatype = "FLT4S",
    gdal = c("COMPRESS=DEFLATE")
  )

  list(
    status = "SUCCESS",
    spp = spp.i,
    bcr = bcr.i,
    year = year.i,
    path = output.path,
    message = ""
  )
}

#INVENTORY#########

#1. Get the list of sampling layers----
sampled <- data.frame(
  file = list.files(
    file.path(root, "output", "5.0", "09_sampling"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(
    file,
    into = c("spf", "spp", "bcr", "year", "filetype"),
    remove = FALSE
  ) |>
  mutate(
    year = as.numeric(year),
    path = file.path(root, "output", "5.0", "09_sampling", file)
  ) |>
  dplyr::filter(year != 1985) |>
  dplyr::select(-filetype, -file, -spf)

#2. Get the list of truncated models ----
truncated <- data.frame(
  file = list.files(
    file.path(root, "output", "5.0", "10_truncated"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(
    file,
    into = c("sppfolder", "bcrfolder", "spp", "bcr", "year", "filetype"),
    remove = FALSE
  ) |>
  mutate(year = as.numeric(year)) |>
  dplyr::select(-filetype)

#2. Check which have been run----
done <- data.frame(
  file = list.files(
    file.path(root, "output", "5.0", "11_packaged"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(
    file,
    into = c("sppfolder", "bcrfolder", "spp", "bcr", "year", "filetype"),
    remove = FALSE
  ) |>
  mutate(year = as.numeric(year)) |>
  dplyr::select(-filetype) |>
  dplyr::filter(sppfolder != "Sampling")

#3. Make the todo list----
#remove species that we are omitting for now
loop <- sampled |>
  inner_join(truncated) |>
  anti_join(done) |>
  arrange(-year, spp, bcr)

#PACKAGE########

#1. Export objects to clusters----
tmpcl <- clusterExport(cl, c("root", "loop"))

#2. Run BRT function in parallel----
print("* Packaging *")
if (nrow(loop) > 0) {
  packaged <- parLapply(cl, X = seq_len(nrow(loop)), fun = brt_package)

  statuses <- vapply(
    packaged,
    function(x) {
      if (is.list(x) && !is.null(x$status)) {
        x$status
      } else {
        "UNKNOWN_RESULT"
      }
    },
    character(1)
  )

  cat("* Packaging result summary *\n")
  print(table(statuses, useNA = "ifany"))

  failed <- packaged[statuses != "SUCCESS"]
  if (length(failed) > 0) {
    cat("* First 20 failures *\n")
    failure.table <- do.call(
      rbind,
      lapply(head(failed, 20), function(x) {
        if (is.list(x) && !is.null(x$status)) {
          data.frame(
            status = x$status,
            spp = x$spp,
            bcr = x$bcr,
            year = x$year,
            path = x$path,
            message = x$message,
            stringsAsFactors = FALSE
          )
        } else {
          data.frame(
            status = "UNKNOWN_RESULT",
            spp = NA_character_,
            bcr = NA_character_,
            year = NA_real_,
            path = NA_character_,
            message = paste(capture.output(str(x)), collapse = " "),
            stringsAsFactors = FALSE
          )
        }
      })
    )
    print(failure.table, row.names = FALSE)
  }
}

#CONCLUDE####

#1. Close clusters----
print("* Shutting down clusters *")
stopCluster(cl)

if (cc) {
  q()
}
