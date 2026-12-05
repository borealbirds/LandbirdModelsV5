# ---
# title: National Models 5.1 - combine covariates
# author: Elly Knight
# created: December 4, 2026
# ---

#NOTES################################

#This script combines the covariates extracted in script 03 with the corrected
#temporally matched GEE covariates extracted in script 03a.

#The covariate extraction objects contain one row for each unique combination
#of project, location, coordinates, and year. A temporary loc_year_id is used
#to join these records to visits. The original visit id is retained in the final object.

#The separate Alaska extraction objects are added to the Google Drive and
#temporally static GEE objects. The corrected temporally matched GEE object was
#extracted for the full dataset and does not require a separate Alaska object.

#PREAMBLE############################

#1. Load packages----

library(tidyverse) #basic data wrangling
library(sf) #basic shapefile handling

#2. Set root path for data on google drive----
root <- "G:/Shared drives/BAM_NationalModels5"

#3. Get extraction methods lookup table----
meth <- readxl::read_excel(
  file.path(root, "NationalModels_V5_VariableList.xlsx"),
  sheet = "ExtractionLookup"
)

#A. ASSEMBLE####

#1. Load data----
load(file.path(root, "Data", "02_NM5.1_data_offsets.Rdata"))

#2. Load extracted covariates and bind the Alaska objects----

#The new temporally matched GEE extraction includes the full dataset, including
#Alaska, so the old Alaska GEE-match object should not be added here.
loc.gee.match <- read.csv(file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.1_data_covariates_GEE-match.csv"
))

loc.gee.static.main <- read.csv(file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.0_data_covariates_GEE-static.csv"
))

loc.gee.static.ak <- read.csv(file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.0_data_covariates_GEE-static_AK.csv"
))

if (any(loc.gee.static.main$id %in% loc.gee.static.ak$id)) {
  stop(
    "The main and Alaska GEE-static extraction objects contain overlapping location-year IDs."
  )
}

loc.gee.static <- bind_rows(loc.gee.static.main, loc.gee.static.ak)

loc.gd.main <- read.csv(
  file = file.path(
    root,
    "Data",
    "Covariates",
    "03_NM5.0_data_covariates_GD.csv"
  )
)

loc.gd.ak <- read.csv(file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.0_data_covariates_GD_AK.csv"
))

if (any(loc.gd.main$id %in% loc.gd.ak$id)) {
  stop(
    "The main and Alaska Google Drive extraction objects contain overlapping location-year IDs."
  )
}

loc.gd <- bind_rows(loc.gd.main, loc.gd.ak)

#There is no separate Alaska SCANFI object. The original SCANFI object is used
#for all locations covered by those layers.
loc.scanfi <- read.csv(file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.0_data_covariates_SCANFI.csv"
))

rm(loc.gee.static.main, loc.gee.static.ak, loc.gd.main, loc.gd.ak)

#3. Rename the location-year ID and remove duplicate location fields----

#Remove location fields from the extraction objects due to rounding errors that
#can cause mismatches. Join explicitly using loc_year_id instead.
location.fields <- c("project", "location", "lat", "lon", "year")

loc.gd <- loc.gd |>
  rename(loc_year_id = id) |>
  dplyr::select(-any_of(location.fields))

loc.scanfi <- loc.scanfi |>
  rename(loc_year_id = id) |>
  dplyr::select(-any_of(location.fields))

loc.gee.static <- loc.gee.static |>
  rename(loc_year_id = id) |>
  dplyr::select(-any_of(location.fields))

loc.gee.match <- loc.gee.match |>
  rename(loc_year_id = id) |>
  dplyr::select(-any_of(location.fields))

#Each extraction object must contain no more than one row per location-year.
extraction.objects <- list(
  "Google Drive" = loc.gd,
  "SCANFI" = loc.scanfi,
  "GEE-static" = loc.gee.static,
  "GEE-match" = loc.gee.match
)

for (i in seq_along(extraction.objects)) {
  if (any(is.na(extraction.objects[[i]]$loc_year_id))) {
    stop(names(extraction.objects)[i], " contains missing location-year IDs.")
  }

  if (anyDuplicated(extraction.objects[[i]]$loc_year_id) > 0) {
    stop(names(extraction.objects)[i], " contains duplicate location-year IDs.")
  }
}

rm(extraction.objects, location.fields)

#4. Attribute to country without changing visit order----
can <- read_sf(file.path(root, "Regions", "CAN_adm", "CAN_adm0.shp")) |>
  dplyr::select(geometry)

visit.sf <- visit |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE)

can <- st_transform(can, st_crs(visit.sf))

visit.country <- visit |>
  mutate(
    country = ifelse(lengths(st_intersects(visit.sf, can)) > 0, "can", "usa")
  )

rm(visit.sf, can)

#5. Add loc_year_id to visit and join together and wrangle----
meth.use <- meth |>
  dplyr::filter(Use == 1)

#Remove 0 values for some layers that should be NAs
#format landcover classes as factors
#create eBird method and make method a factor
#zero out heights < 0.1 and NA the height cv values for those
#convert SCANFI species variables to biomass and remove biomass

scanfi_1km <- c(
  "SCANFIBalsamFir_1km",
  "SCANFIBlackSpruce_1km",
  "SCANFIprcC_1km",
  "SCANFIprcD_1km",
  "SCANFIDouglasFir_1km",
  "SCANFIJackPine_1km",
  "SCANFILodgepolePine_1km",
  "SCANFIPonderosaPine_1km",
  "SCANFITamarack_1km",
  "SCANFIWhiteRedPine_1km"
)

scanfi_5x5 <- c(
  "SCANFIBalsamFir_5x5",
  "SCANFIBlackSpruce_5x5",
  "SCANFIprcC_5x5",
  "SCANFIprcD_5x5",
  "SCANFIDouglasFir_5x5",
  "SCANFIJackPine_5x5",
  "SCANFILodgepolePine_5x5",
  "SCANFIPonderosaPine_5x5",
  "SCANFITamarack_5x5",
  "SCANFIWhiteRedPine_5x5"
)

visit.covs <- visit.country |>
  mutate(loc_year_id = paste(project, location, lat, lon, year, sep = "_")) |>
  left_join(loc.gd, by = "loc_year_id", relationship = "many-to-one") |>
  left_join(loc.scanfi, by = "loc_year_id", relationship = "many-to-one") |>
  left_join(loc.gee.static, by = "loc_year_id", relationship = "many-to-one") |>
  left_join(loc.gee.match, by = "loc_year_id", relationship = "many-to-one") |>
  dplyr::select(-loc_year_id) |>
  dplyr::select(all_of(colnames(visit.country)), all_of(meth.use$Label)) |>
  mutate(
    NLCD_1km = ifelse(NLCD_1km == 0, NA, NLCD_1km),
    VLCE_1km = ifelse(VLCE_1km == 0, NA, VLCE_1km),
    usroad_1km = ifelse(country == "usa", usroad_1km, NA),
    usroad_5x5 = ifelse(country == "usa", usroad_5x5, NA),
    canroad_1km = ifelse(country == "can", canroad_1km, NA),
    canroad_5x5 = ifelse(country == "can", canroad_5x5, NA)
  ) |>
  mutate(
    MODISLCC_1km = factor(MODISLCC_1km),
    MODISLCC_5x5 = factor(MODISLCC_5x5),
    SCANFI_1km = factor(SCANFI_1km),
    NLCD_1km = factor(NLCD_1km),
    ABoVE_1km = factor(ABoVE_1km),
    VLCE_1km = factor(VLCE_1km),
    SurfaceWater_1km = factor(SurfaceWater_1km),
    tagMethod = factor(tagMethod)
  ) |>
  mutate(
    method = ifelse(source == "eBird", "eBird", as.character(tagMethod)),
    method = factor(method, levels = c("PC", "eBird", "1SPM", "1SPT"))
  ) |>
  mutate(
    SCANFIheight_1km = ifelse(SCANFIheight_1km < 0.1, 0, SCANFIheight_1km),
    SCANFIheight_5x5 = ifelse(SCANFIheight_5x5 < 0.1, 0, SCANFIheight_5x5),
    SCANFIheightcv_1km = ifelse(SCANFIheight_1km < 0.1, NA, SCANFIheightcv_1km),
    SCANFIheightcv_5x5 = ifelse(SCANFIheight_5x5 < 0.1, NA, SCANFIheightcv_5x5),
    ETHheight_1km = ifelse(ETHheight_1km < 0.1, 0, ETHheight_1km),
    ETHheight_5x5 = ifelse(ETHheight_5x5 < 0.1, 0, ETHheight_5x5),
    ETHheightcv_1km = ifelse(ETHheight_1km < 0.1, NA, ETHheightcv_1km),
    ETHheightcv_5x5 = ifelse(ETHheight_5x5 < 0.1, NA, ETHheightcv_5x5),
    LFheigth_1km = ifelse(LFheigth_1km < 0.1, 0, LFheigth_1km),
    LFheigth_5x5 = ifelse(LFheigth_5x5 < 0.1, 0, LFheigth_5x5),
    LFheigthcv_1km = ifelse(LFheigth_1km < 0.1, NA, LFheigthcv_1km),
    LFheigthcv_5x5 = ifelse(LFheigth_1km < 0.1, NA, LFheigthcv_5x5)
  )

#B. SANITY CHECKS####

#1. Take a sample of the visits to look at each covariate----
set.seed(1234)
visit.sample <- visit.covs |>
  sample_n(min(10000, nrow(visit.covs)))

#2. Remove biomass variables----
meth.plot <- meth.use |>
  dplyr::filter(!Label %in% c("SCANFIbiomass_1km", "SCANFIbiomass_5x5"))

#3. Plot to a folder----
dir.create(
  file.path(root, "Data", "Covariates", "Plots", "NA"),
  recursive = TRUE,
  showWarnings = FALSE
)
dir.create(
  file.path(root, "Data", "Covariates", "Plots", "Cov"),
  recursive = TRUE,
  showWarnings = FALSE
)

for (i in 1:nrow(meth.plot)) {
  visit.i <- visit.sample |>
    dplyr::select(lat, lon, all_of(meth.plot$Label[i])) |>
    data.table::setnames(c("lat", "lon", "cov")) |>
    mutate(na = ifelse(is.na(cov), "NA", "VALUE"))

  plot.na.i <- ggplot(visit.i) +
    geom_point(aes(x = lon, y = lat, colour = na))

  ggsave(
    filename = file.path(
      root,
      "Data",
      "Covariates",
      "Plots",
      "NA",
      paste0(meth.plot$Label[i], ".jpeg")
    ),
    plot = plot.na.i,
    width = 10,
    height = 8
  )

  plot.i <- ggplot(visit.i) +
    geom_point(aes(x = lon, y = lat, colour = cov))

  ggsave(
    filename = file.path(
      root,
      "Data",
      "Covariates",
      "Plots",
      "Cov",
      paste0(meth.plot$Label[i], ".jpeg")
    ),
    plot = plot.i,
    width = 10,
    height = 8
  )

  print(paste0("Finished plot ", i, " of ", nrow(meth.plot)))
}

#C. SAVE#####
visit <- visit.covs

save(
  visit,
  bird,
  offsets,
  file = file.path(root, "Data", "03_NM5.1_data_covariates.Rdata")
)
