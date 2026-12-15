# ---
# title: National Models 5.1 - stack and crop rasters for subunit prediction
# author: Elly Knight
# created: December 15, 2026
# ---

#NOTES################################

# This script creates V5.1 prediction stacks on the common ESRI:102001
# 1 km study-area grid. Continuous predictors are projected with bilinear
# interpolation and categorical predictors with nearest-neighbour interpolation.
#
# Outputs are written to gis/stacks/5.1. Existing V5.0 stacks are retained in
# gis/stacks/5.0.

#PREAMBLE############################

#1. Load packages----
library(tidyverse)
library(terra)
library(sf)
library(nngeo)
library(tidyterra)

#2. Set paths----
root <- "G:/Shared drives/BAM_NationalModels5"
stack.dir <- file.path(root, "gis", "stacks", "5.1")
check.dir <- file.path(stack.dir, "CheckPlots")
dir.create(check.dir, recursive=TRUE, showWarnings=FALSE)

#3. Load V5.1 data package and common template----
load(file.path(root, "Data", "04_NM5.1_data_stratify.Rdata"))
template <- rast(file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif"))

#4. Get buffered region polygons on the template CRS----
bcr.out <- read_sf(file.path(root, "Regions", "BAM_BCR_NationalModel_Buffered.shp"))
bcr.template <- bcr.out |>
  st_transform(crs(template))

#GET PREDICTION RASTER LOCATIONS######

#1. Inventory available prediction rasters----
files <- data.frame(
  path=list.files(
    file.path(root, "PredictionRasters"),
    full.names=TRUE,
    recursive=TRUE,
    pattern="*.tif"
  ),
  file=list.files(
    file.path(root, "PredictionRasters"),
    full.names=FALSE,
    recursive=TRUE,
    pattern="*.tif"
  )
) |>
  dplyr::filter(
    str_sub(file, 1, 7) != "Archive",
    str_sub(file, -3, -1) != "xml"
  ) |>
  rowwise() |>
  mutate(
    int=str_locate_all(file, "/"),
    int=max(int)
  ) |>
  ungroup() |>
  mutate(file=str_sub(file, int + 1, 100)) |>
  separate(file, into=c("var", "scale", "year", "filetype"), remove=FALSE) |>
  mutate(year=as.numeric(ifelse(is.na(filetype), NA, year))) |>
  dplyr::filter(
    !var %in% c("Standardized", "VLCE100"),
    scale != "100m"
  ) |>
  mutate(cov=paste0(var, "_", scale)) |>
  unique()

#2. Add temporally mismatched duplicates----
add <- files |>
  dplyr::filter(cov %in% c("ERAPPTsm_1km", "ERATavesm_1km")) |>
  mutate(cov=gsub(pattern="sm", replacement="smt", x=cov))

files.use <- rbind(files, add) |>
  arrange(cov, year)

#3. Check the raster inventory against the V5.1 covariate list----
missing <- data.frame(list=names(covlist)) |>
  dplyr::filter(!list %in% c(files.use$cov, "bcr"))

if(nrow(missing) > 0){
  print(missing)
  stop("Prediction rasters are missing for one or more V5.1 covariates.")
}

#4. Get predictors that use the preceding year----
meth <- readxl::read_excel(
  file.path(root, "NationalModels_V5_VariableList.xlsx"),
  sheet="ExtractionLookup"
)

lag <- meth |>
  dplyr::filter(YearMatch == -1)

#5. Match each predictor to the nearest available year----
covs <- unique(files.use$cov)
years <- seq(1985, 2020, 5)
year.out <- data.frame()

for(i in seq_along(covs)){
  cov.i <- files.use |>
    dplyr::filter(cov == covs[i])

  if(is.na(cov.i$year)[1]){
    year.out <- rbind(
      year.out,
      data.frame(cov=covs[i], year=NA, predyear=years)
    )
  } else {
    if(covs[i] %in% lag$Label){
      cov.i$year <- cov.i$year + 1
    }

    dt <- data.table::data.table(
      year=unique(cov.i$year),
      val=unique(cov.i$year)
    )
    year.i <- dt[
      data.table::data.table(year=years),
      on="year",
      roll="nearest"
    ]$val

    if(covs[i] %in% lag$Label){
      year.i <- year.i - 1
    }

    year.out <- rbind(
      year.out,
      data.frame(cov=covs[i], year=year.i, predyear=years)
    )
  }
}

#6. Attach source paths----
files.year <- year.out |>
  left_join(files.use, multiple="all") |>
  unique() |>
  dplyr::select(cov, predyear, year, path)

if(any(is.na(files.year$path))){
  print(files.year[is.na(files.year$path), ])
  stop("One or more V5.1 covariate-year combinations lack a raster path.")
}

#MAKE STACKS####

#1. Set up subunit-year combinations----
units <- bcr.out |>
  st_drop_geometry() |>
  mutate(bcr=paste0(country, subUnit)) |>
  unique() |>
  expand_grid(year=years)

#2. Identify categorical predictors----
fact <- names(cov)[sapply(cov, is.factor)]

for(i in seq_len(nrow(units))){
  bcr.i <- as.character(units$bcr[i])
  year.i <- units$year[i]

  covlist.i <- covlist |>
    dplyr::filter(bcr == bcr.i) |>
    pivot_longer(-bcr, names_to="cov", values_to="use") |>
    dplyr::filter(use == TRUE)

  files.i <- files.year |>
    dplyr::filter(
      cov %in% covlist.i$cov,
      predyear == year.i
    )

  if(nrow(files.i) != nrow(covlist.i)){
    stop("Unexpected predictor count for ", bcr.i, " in ", year.i, ".")
  }

  shp.i <- bcr.template |>
    dplyr::filter(
      country == units$country[i],
      subUnit == units$subUnit[i]
    )

  stopifnot(nrow(shp.i) == 1)
  shp.v <- vect(shp.i)

  # Every layer is projected directly to this common target geometry.
  template.i <- crop(template, shp.v, snap="out")
  stack.layers <- vector("list", nrow(files.i))

  for(j in seq_len(nrow(files.i))){
    rast.i <- rast(files.i$path[j])
    method.i <- if(files.i$cov[j] %in% fact) "near" else "bilinear"

    aligned.i <- project(
      rast.i,
      template.i,
      method=method.i
    ) |>
      mask(shp.v, touches=TRUE)

    stopifnot(compareGeom(
      aligned.i,
      template.i,
      lyrs=FALSE,
      stopOnError=FALSE
    ))

    if(files.i$cov[j] %in% fact){
      cov.i <- cov[, files.i$cov[j]]
      colnames(cov.i) <- "cov"
      covlevels <- data.frame(
        ID=seq_along(levels(cov.i$cov)),
        class_name=levels(cov.i$cov)
      )
      levels(aligned.i) <- covlevels
      aligned.i <- as.factor(aligned.i)
    }

    names(aligned.i) <- files.i$cov[j]
    stack.layers[[j]] <- aligned.i

    if(j == 1){
      plot.i <- ggplot() +
        geom_spatraster(data=aligned.i) +
        geom_sf(data=shp.i, fill=NA, colour="black", linewidth=2)

      ggsave(
        plot.i,
        filename=file.path(
          check.dir,
          paste0(bcr.i, "_", year.i, ".jpeg")
        ),
        width=6,
        height=4
      )
    }

    cat(
      "Finished raster", j, "of", nrow(files.i),
      "for", bcr.i, year.i, "\n"
    )
  }

  stack.i <- do.call(c, stack.layers)

  meth.i <- rast(template.i)
  levels(meth.i) <- levels(visit$method)
  values(meth.i) <- factor("PC", levels=levels(visit$method))

  year.r <- rast(template.i)
  values(year.r) <- year.i

  meth.year.i <- c(meth.i, year.r) |>
    mask(shp.v, touches=TRUE)
  names(meth.year.i) <- c("method", "year")

  stack.out <- c(meth.year.i, stack.i)

  stopifnot(same.crs(stack.out, template))
  stopifnot(all(res(stack.out) == res(template)))
  stopifnot(all(abs(origin(stack.out) - origin(template)) < 0.0001))

  output.path <- file.path(
    stack.dir,
    paste0(bcr.i, "_", year.i, ".tif")
  )

  writeRaster(stack.out, output.path, overwrite=TRUE)

  rm(
    rast.i, aligned.i, stack.layers, stack.i, stack.out,
    meth.i, year.r, meth.year.i, template.i, shp.i, shp.v
  )
  gc()
}

#CHECK OUTPUTS####

files.stack <- data.frame(
  file=list.files(stack.dir, pattern="*.tif")
) |>
  separate(file, into=c("bcr", "year", "tif"), remove=FALSE) |>
  mutate(
    year=as.numeric(year),
    country=str_sub(bcr, 1, 3),
    subUnit=as.numeric(str_sub(bcr, 4, 10))
  )

todo.stack <- anti_join(units, files.stack)
cat("Missing stacks:", nrow(todo.stack), "\n")

corrupt <- data.frame()
for(i in seq_len(nrow(files.stack))){
  stack.path <- file.path(stack.dir, files.stack$file[i])
  stack.i <- try(rast(stack.path), silent=TRUE)

  if(inherits(stack.i, "try-error")){
    corrupt <- rbind(corrupt, files.stack[i, ])
  }
}

cat("Corrupt stacks:", nrow(corrupt), "\n")
