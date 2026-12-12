# ---
# title: National Models 5.0 - truncate predictions
# author: Elly Knight
# created: June 4, 2026
# ---

#NOTES################################

# This script tidies up predictions to remove extreme values and overprediction via four steps.

# 1) Truncation of extreme values. This is a two-stage trunation using 1) species-specific densities based on the counts in the raw data using the output of gis/packaging/TruncationValues.R, and 2) a 99.9% quantile.

# 2) Range limitation is done using the output of `gis/packaging/RangeLimitation.R`

# 3) The data limit based on the output of 'gis/packaging/DataExtent.R'

# 4) Each averaged raster is also masked by water bodies, given that we are modelling landbirds.

# This script also transforms predictions from 5072 to the common ESRI:102001 study area template due to changes in projection decisions part way through the modelling process. Range and mask rasters are already aligned to this template.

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
  cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
  if (is.na(cores) || cores < 1) {
    cores <- 24
  }
}
if (!cc) {
  cores <- 6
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

#6. Set aligned raster paths ----
template.path <- file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif")
water.ca.path <- file.path(root, "gis", "WaterMask_Canada.tif")
water.us.path <- file.path(root, "gis", "WaterMask_US.tif")
limit.path <- file.path(root, "gis", "DataLimitationsMask.tif")

#7. Load study area template ----
template.check <- rast(template.path)

#8. Subunit polygons----
print("* Getting bcrs *")
bcr.country <- read_sf(file.path(
  root,
  "gis",
  "Subregions_Mosaics_EPSG3978.shp"
)) |>
  st_transform(crs(template.check))

#9. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(sf))
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(terra))

#10. Truncation values ----
load(file.path(root, "data", "SpeciesPredictionTruncationValues.Rdata"))

#FUNCTION###########

#1. Set up the loop----
brt_truncate <- function(i) {
  spp.i <- loop$spp[i]
  year.i <- loop$year[i]
  bcr.i <- loop$bcr[i]

  #2. Get the supporting rasters ----
  template <- rast(template.path)
  water_ca <- rast(water.ca.path)
  water_us <- rast(water.us.path)
  limit <- rast(limit.path)

  #3. Get the BCR boundary & correct water mask ----
  sf.i <- bcr.country |>
    dplyr::filter(bcr == bcr.i)

  stopifnot(nrow(sf.i) == 1)

  # Crop the common template to this subunit before projecting. This keeps
  # the common resolution and origin without using align_only, which is not
  # supported by the terra version installed on the cluster.
  template.i <- crop(template, vect(sf.i), snap = "out")

  if (bcr.i == "Canada" | str_sub(bcr.i, 1, 3) == "can") {
    water <- water_ca
  } else {
    water <- water_us
  }

  #4. Get list of predictions, extrapolations, sampling layers----
  if (!bcr.i %in% c("Canada", "Alaska", "Lower48")) {
    files.i <- sampled |>
      dplyr::filter(spp == spp.i, year == year.i, bcr == bcr.i) |>
      rename(samplepath = path) |>
      mutate(
        predpath = file.path(
          root,
          "output",
          "5.0",
          "07_predictions",
          spp,
          paste0(spp, "_", bcr.i, "_", year, ".tif")
        )
      )
  } else {
    files.i <- sampled |>
      dplyr::filter(spp == spp.i, year == year.i, bcr == bcr.i) |>
      rename(samplepath = path) |>
      mutate(
        predpath = file.path(
          root,
          "output",
          "5.0",
          "08_mosaics",
          bcr.i,
          spp,
          paste0(spp, "_", year, ".tif")
        )
      )
  }

  #5. Read in the predictions----
  rast.i <- try(rast(files.i$predpath), silent = TRUE)

  if (inherits(rast.i, "try-error")) {
    return(list(
      status = "READ_FAILED",
      spp = spp.i,
      bcr = bcr.i,
      year = year.i,
      path = files.i$predpath,
      message = as.character(rast.i)
    ))
  }

  #Project once if needed while retaining prediction coverage
  aligned.i <- same.crs(rast.i, template) &
    all(abs(res(rast.i) - res(template)) < 0.0001) &
    all(abs(origin(rast.i) - origin(template)) < 0.0001)

  if (!aligned.i) {
    rast.i <- try(
      terra::project(
        rast.i,
        template.i,
        method = "bilinear"
      ),
      silent = TRUE
    )

    if (inherits(rast.i, "try-error")) {
      return(list(
        status = "PROJECT_FAILED",
        spp = spp.i,
        bcr = bcr.i,
        year = year.i,
        path = files.i$predpath,
        message = as.character(rast.i)
      ))
    }
  }

  stopifnot(same.crs(rast.i, template))
  stopifnot(all(abs(res(rast.i) - res(template)) < 0.0001))
  stopifnot(all(abs(origin(rast.i) - origin(template)) < 0.0001))

  #6. Truncate by density quantile ----

  #Get truncation values
  qsp <- q.out[q.out$spp == spp.i, ]$densmax

  #truncate
  truncate.i <- clamp(rast.i, upper = qsp, values = TRUE)
  rm(rast.i)

  #7. Secondary upper truncation ----

  #take the mean first to get a global value
  mn.i <- app(truncate.i, mean, na.rm = TRUE)

  q99 <- global(mn.i, quantile, probs = 0.999, na.rm = TRUE)[1, 1]
  if (is.na(q99)) {
    return(list(
      status = "Q99_NA",
      spp = spp.i,
      bcr = bcr.i,
      year = year.i,
      path = files.i$predpath,
      message = "The projected and truncated prediction contained no finite values."
    ))
  }

  truncate2.i <- clamp(truncate.i, upper = q99, values = TRUE)
  rm(truncate.i)

  #8. Mask outside range----
  range.i <- rast(file.path(root, "gis", "ranges", paste0(spp.i, ".tif")))

  stopifnot(same.crs(range.i, template))
  stopifnot(all(abs(res(range.i) - res(template)) < 0.0001))
  stopifnot(all(abs(origin(range.i) - origin(template)) < 0.0001))

  range.i <- range.i |>
    crop(truncate2.i) |>
    extend(truncate2.i)

  stopifnot(compareGeom(
    range.i,
    truncate2.i,
    lyrs = FALSE,
    stopOnError = FALSE
  ))

  mask.i <- truncate2.i * range.i
  mask.i[is.na(mask.i)] <- 0
  rm(range.i, truncate2.i)

  #9. Crop to subunit ----
  out.i <- mask.i |>
    crop(vect(sf.i), mask = TRUE)
  rm(mask.i)

  #10. Crop aligned masks to output extent ----
  limit.i <- crop(limit, out.i)
  water.i <- crop(water, out.i)

  #11. Mask by water and NA layer ----
  out.i <- out.i |>
    mask(limit.i) |>
    mask(water.i, inverse = TRUE)

  stopifnot(same.crs(out.i, template))
  stopifnot(all(abs(res(out.i) - res(template)) < 0.0001))
  stopifnot(all(abs(origin(out.i) - origin(template)) < 0.0001))

  #12. Add some attributes----
  attr(out.i, "species") <- spp.i
  attr(out.i, "subunit") <- bcr.i
  attr(out.i, "year") <- year.i

  #13. Make folders as needed-----
  if (!(file.exists(file.path(root, "output", "5.0", "10_truncated", spp.i)))) {
    dir.create(file.path(root, "output", "5.0", "10_truncated", spp.i))
  }

  if (
    !(file.exists(file.path(
      root,
      "output",
      "5.0",
      "10_truncated",
      spp.i,
      bcr.i
    )))
  ) {
    dir.create(file.path(root, "output", "5.0", "10_truncated", spp.i, bcr.i))
  }

  #14. Save----
  output.path <- file.path(
    root,
    "output",
    "5.0",
    "10_truncated",
    spp.i,
    bcr.i,
    paste0(spp.i, "_", bcr.i, "_", year.i, ".tif")
  )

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
#remove 1985 - we're not providing those predictions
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

#2. Check which have been run----
done <- data.frame(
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

#3. Make the todo list----
#remove species that we are omitting for now
loop <- sampled |>
  anti_join(done) |>
  arrange(-year, spp, bcr) |>
  dplyr::filter(!bcr %in% c("Canada", "Alaska", "Lower48"))

#PACKAGE########

#1. Export objects to clusters----
tmpcl <- clusterExport(
  cl,
  c(
    "loop",
    "sampled",
    "bcr.country",
    "root",
    "q.out",
    "template.path",
    "water.ca.path",
    "water.us.path",
    "limit.path"
  )
)

#2. Run BRT function in parallel----
print("* Truncating *")
if (nrow(loop) > 0) {
  truncated <- parLapply(cl, X = seq_len(nrow(loop)), fun = brt_truncate)

  statuses <- vapply(
    truncated,
    function(x) {
      if (is.list(x) && !is.null(x$status)) {
        x$status
      } else {
        "UNKNOWN_RESULT"
      }
    },
    character(1)
  )

  cat("* Truncation result summary *\n")
  print(table(statuses, useNA = "ifany"))

  failed <- truncated[statuses != "SUCCESS"]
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
