# ---
# title: National Models - study area raster template
# author: Elly Knight, Codex 5.6 Sol
# created: December 7, 2026
# ---

#NOTES################################

#This script creates a common 1 km raster template for Canada, Alaska, and the Lower 48 in ESRI:102001.

#The template extent is snapped outwards to exact 1 km coordinates so that all rasters cropped from this template have the same grid origin.

#Cells within the study area have a value of 1 and cells outside the study area are NA.

#The output from this script is used to align raster outputs from both National Models 5.0 and 5.1.

#PREAMBLE############################

#1. Load packages----
library(tidyverse) #basic data wrangling
library(terra) #basic raster handling
library(sf) #basic shapefile handling

#2. Set root path for data on google drive----
root <- "G:/Shared drives/BAM_NationalModels5"

#STUDY AREA##########################

#1. Set projection and resolution----
template.crs <- "ESRI:102001"
template.res <- 1000

#2. Read in study area polygons----
regions <- c("Canada", "Alaska", "Lower48")

study.regions <- read_sf(file.path(
  root,
  "gis",
  "Subregions_Mosaics_EPSG3978.shp"
)) |>
  dplyr::filter(bcr %in% regions)

#3. Check that all study regions are present----
stopifnot(nrow(study.regions) == length(regions))
stopifnot(setequal(study.regions$bcr, regions))

#4. Put the study area together----
study.area <- study.regions |>
  st_make_valid() |>
  st_transform(template.crs) |>
  st_union() |>
  st_as_sf()

#TEMPLATE############################

#1. Get the study area extent----
study.ext <- st_bbox(study.area)

#2. Snap the extent outwards to the 1 km grid----
template.xmin <- floor(study.ext[["xmin"]] / template.res) * template.res
template.xmax <- ceiling(study.ext[["xmax"]] / template.res) * template.res
template.ymin <- floor(study.ext[["ymin"]] / template.res) * template.res
template.ymax <- ceiling(study.ext[["ymax"]] / template.res) * template.res

#3. Create the template raster----
template <- rast(
  xmin = template.xmin,
  xmax = template.xmax,
  ymin = template.ymin,
  ymax = template.ymax,
  resolution = template.res,
  crs = template.crs
)
names(template) <- "study_area"

#4. Set output path----
template.path <- file.path(root, "gis", "StudyAreaTemplate_ESRI102001_1km.tif")

#5. Rasterize the study area and save----
template <- rasterize(
  vect(study.area),
  template,
  field = 1,
  background = 255,
  touches = TRUE,
  filename = template.path,
  overwrite = TRUE,
  wopt = list(datatype = "INT1U", NAflag = 255, gdal = c("COMPRESS=DEFLATE"))
)

#6. Check the output grid----
stopifnot(same.crs(template, template.crs))
stopifnot(all(res(template) == template.res))
stopifnot(all(abs(origin(template)) < 0.0001))
stopifnot(xmin(template) <= study.ext[["xmin"]])
stopifnot(xmax(template) >= study.ext[["xmax"]])
stopifnot(ymin(template) <= study.ext[["ymin"]])
stopifnot(ymax(template) >= study.ext[["ymax"]])
stopifnot(all(minmax(template) == 1))

#7. Report output----
print(template)
print(template.path)
