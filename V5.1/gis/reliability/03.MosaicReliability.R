# ---
# Title: Mosaicing model reliability layers
# Author: Elly Knight
# Date: June 2025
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

#4. Get overlap raster----
MosaicOverlap <- rast(file.path(root, "gis", "ModelOverlap.tif"))

#5. List of rasters----
extrap <- data.frame(
  file = list.files(
    file.path(root, "gis", "extrapolation_5.1"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(file, into = c("bcr", "year", "filetype"), remove = FALSE) |>
  mutate(
    year = as.numeric(year),
    path = file.path(root, "gis", "extrapolation_5.1", file),
    layer = "extrapolation"
  ) |>
  dplyr::select(-file)

train <- data.frame(
  file = list.files(
    file.path(root, "gis", "samplingdensity", "train"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(file, into = c("bcr", "year", "filetype"), remove = FALSE) |>
  mutate(
    year = as.numeric(year),
    path = file.path(root, "gis", "samplingdensity", "train", file),
    layer = "train"
  ) |>
  dplyr::select(-file)

test <- data.frame(
  file = list.files(
    file.path(root, "gis", "samplingdensity", "test"),
    pattern = "*.tif",
    recursive = TRUE
  )
) |>
  separate(file, into = c("bcr", "year", "filetype"), remove = FALSE) |>
  mutate(
    year = as.numeric(year),
    path = file.path(root, "gis", "samplingdensity", "test", file),
    layer = "test"
  ) |>
  dplyr::select(-file)

files <- rbind(extrap, train, test)

#6. Subunit polygons----
bcr.country <- read_sf(file.path(root, "gis", "Subregions_unbuffered.shp"))

#7. Mosaic polygons----
print("* Mosaicing bcrs *")

akbox <- st_as_sfc(st_bbox(
  c(xmin = -3693930, ymin = 2187083, xmax = -1617275, ymax = 4562389),
  crs = st_crs(bcr.country)
))

bcr.can <- bcr.country |>
  dplyr::filter(country == "can") |>
  st_union() |>
  st_transform(crs(template)) |>
  vect() |>
  aggregate() |>
  fillHoles() |>
  st_as_sf()

bcr.ak <- bcr.country |>
  dplyr::filter(bcr %in% c("usa41423", "usa2", "usa40", "usa43", "usa5")) |>
  st_crop(akbox) |>
  st_union() |>
  st_transform(crs(template)) |>
  vect() |>
  aggregate() |>
  fillHoles() |>
  st_as_sf()

bcr.48 <- bcr.country |>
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
  ) |>
  st_difference(akbox) |>
  st_union() |>
  st_transform(crs(template)) |>
  vect() |>
  aggregate() |>
  fillHoles() |>
  st_as_sf()

#8. Get the water layer----
water_can <- read_sf(file.path(root, "gis", "WaterMask_Canada.shp")) |>
  vect()

water_usa <- read_sf(file.path(root, "gis", "WaterMask_US.shp")) |>
  vect()

#MOSAIC#######

#1. Set up to loop through years ----
todo <- expand.grid(
  year = seq(1990, 2020, 5),
  bcr = c("Canada", "Alaska", "Lower48")
)

#2. Get ones that are done ----
done <- data.frame(
  file = list.files(
    file.path(root, "output", "5.1", "11_packaged", "Sampling"),
    recursive = TRUE,
    pattern = "*.tif"
  )
) |>
  separate(file, into = c("folder", "bcr", "year", "filetype")) |>
  dplyr::select(bcr, year) |>
  mutate(year = as.numeric(year))

#3. Make to do list ----
loop <- todo |>
  anti_join(done)

for (i in seq_len(nrow(loop))) {
  year.i <- loop$year[i]
  country.i <- loop$bcr[i]

  #2. Filter to the year ----
  files.year <- dplyr::filter(files, year == year.i)

  #filter to the right list for country
  if (country.i == "Canada") {
    files.bcr <- files.year |>
      dplyr::filter(str_sub(bcr, 1, 3) == "can")
    bcr <- bcr.can
    water <- water_can
  }

  if (country.i == "Alaska") {
    files.bcr <- files.year |>
      dplyr::filter(bcr %in% c("usa41423", "usa2", "usa40", "usa43", "usa5"))
    bcr <- bcr.ak
    water <- water_usa
  }

  if (country.i == "Lower48") {
    files.bcr <- files.year |>
      dplyr::filter(
        bcr %in%
          c(
            "usa5",
            "usa9",
            "usa10",
            "usa11",
            "usa13",
            "usa14",
            "usa23",
            "usa28"
          )
      )
    bcr <- bcr.48
    water <- water_usa
  }

  #3. Get the files for each layer ----
  files.extrap <- files.bcr |>
    dplyr::filter(layer == "extrapolation")
  files.train <- files.bcr |>
    dplyr::filter(layer == "train")
  files.test <- files.bcr |>
    dplyr::filter(layer == "test")

  #4. Import, mosaic, and sum rasters-------
  mosaic.extrap <- lapply(files.extrap$path, rast) |>
    sprc() |>
    mosaic(fun = "sum")
  mosaic.train <- lapply(files.train$path, rast) |>
    sprc() |>
    mosaic(fun = "sum")
  mosaic.test <- lapply(files.test$path, rast) |>
    sprc() |>
    mosaic(fun = "sum")

  #5. Match overlap raster to reliability layers----
  if(same.crs(MosaicOverlap, mosaic.extrap[[1]])){
    overlap.i <- resample(MosaicOverlap, mosaic.extrap[[1]], method="near")
  } else {
    overlap.i <- project(MosaicOverlap, mosaic.extrap[[1]], method="near")
  }

  #6. Divide extrapolation layers by number of overlaps, average -----
  mean.extrap <- mean(mosaic.extrap / overlap.i, na.rm = TRUE)
  mean.train <- mean(mosaic.train / overlap.i, na.rm = TRUE)
  mean.test <- mean(mosaic.test / overlap.i, na.rm = TRUE)

  #7. Crop the study area template to the mosaic extent ----
  template.i <- crop(template, vect(bcr), snap="out")

  #8. Stack, project, and crop ----
  out <- c(mean.extrap, mean.train, mean.test) |>
    project(template.i, method="bilinear") |>
    mask(template.i) |>
    mask(vect(bcr))

  stopifnot(same.crs(out, template))
  stopifnot(all(res(out) == res(template)))
  stopifnot(all(abs(origin(out) - origin(template)) < 0.0001))

  #9. Fix names ----
  names(out) <- c(
    "extrapolation",
    "samplingdensity_train",
    "samplingdensity_test"
  )

  #10. Make folder as needed ----
  if (
    !(file.exists(file.path(
      root,
      "output", "5.1",
      "11_packaged",
      "Sampling",
      country.i
    )))
  ) {
    dir.create(file.path(
      root,
      "output", "5.1",
      "11_packaged",
      "Sampling",
      country.i
    ))
  }

  #11. Save
  writeRaster(
    out,
    file.path(
      root,
      "output", "5.1",
      "11_packaged",
      "Sampling",
      country.i,
      paste0(country.i, "_", year.i, ".tif")
    ),
    overwrite = T,
    datatype = "FLT4S",
    gdal = c("COMPRESS=DEFLATE")
  )

  cat(i, "  ")
}
