# ---
# title: National Models 5.1 - extract temporally matched GEE covariates
# author: Elly Knight
# created: November 29, 2026
# ---

#NOTES################################

# This script re-extracts the temporally matched covariates directly from
# Google Earth Engine.

# This script only performs the replacement extractions. The extracted
# covariates are combined with outputs from the other extraction approaches
# in the 03b combination script.

#PREAMBLE############################

#1. Load packages----

library(tidyverse) #basic data wrangling
library(terra) #basic raster handling
library(sf) #basic shapefile handling
library(exactextractr) #fast & efficient raster extraction

# Declare the Python dependencies before rgee initializes reticulate.
reticulate::py_require(c("earthengine-api", "numpy", "ee-extra"))
library(rgee) #Google Earth Engine interface

#2. Initialize Google Earth Engine----
ee_Initialize()

#3. Set root path for data on google drive----
root <- "G:/Shared drives/BAM_NationalModels5"

#4. Get extraction methods lookup table----
meth <- readxl::read_excel(
  file.path(root, "NationalModels_V5_VariableList.xlsx"),
  sheet = "ExtractionLookup"
)

#A. DATA PREP####

#1. Load data----
load(file.path(root, "data", "02_NM5.1_data_offsets.Rdata"))
rm(bird)
rm(offsets)

#2. Create sf object of just location*year for annual layers----
loc.yr <- visit |>
  dplyr::select(project, location, lat, lon, year) |>
  unique() |>
  mutate(id = paste(project, location, lat, lon, year, sep = "_")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(crs = 5072)

#EXTRA. Test sample dataset----
# set.seed(1234)
# loc.n <- loc.yr |>
#   sample_n(100)
loc.n <- loc.yr

#3. Buffer location objects----
#200 m radius for local extent
#2 km radius to landscape extent
loc.buff <- st_buffer(loc.n, 200)
loc.buff2 <- st_buffer(loc.n, 2000)

#B. EXTRACT TEMPORALLY MATCHED COVARIATES FROM GEE####

#0. Get list of temporally matched layers to rerun----
meth.gee <- dplyr::filter(
  meth,
  Source == "Google Earth Engine",
  TemporalResolution == "match"
)

if (anyDuplicated(meth.gee$Label) > 0) {
  duplicate.labels <- unique(meth.gee$Label[duplicated(meth.gee$Label)])
  stop(
    "The temporally matched extraction lookup contains duplicate labels: ",
    paste(duplicate.labels, collapse = ", "),
    "."
  )
}

#1. Set output locations----
gee.match.dir <- file.path(root, "Data", "Covariates", "GEE", "Match_5.1")

gee.match.file <- file.path(
  root,
  "Data",
  "Covariates",
  "03_NM5.1_data_covariates_GEE-match.csv"
)

#2. Plain dataframe for joining to output----
loc.gee <- data.frame(loc.n) |>
  dplyr::select(-geometry)

if (anyDuplicated(loc.gee$id) > 0) {
  stop("Location-year IDs are not unique before GEE extraction.")
}

n.loc <- nrow(loc.gee)

#3. Set up to loop through the layers----
#not worth stacking because almost all layers have different temporal filtering settings and scales
for (i in seq_len(nrow(meth.gee))) {
  #4. Identify years of imagery----
  years.gee <- seq(meth.gee$GEEYearMin[i], meth.gee$GEEYearMax[i])

  #5. Match year of imagery to year of data----
  dt <- data.table::data.table(year = years.gee, val = years.gee)
  data.table::setattr(dt, "sorted", "year")
  data.table::setkey(dt, year)
  loc.n.i <- loc.n
  loc.n.i$yearrd <- dt[data.table::J(loc.n$year), roll = "nearest"]$val

  if (meth.gee$Extraction[i] == "radius") {
    if (meth.gee$RadiusExtent[i] == 200) {
      loc.radius.i <- loc.buff
    } else if (meth.gee$RadiusExtent[i] == 2000) {
      loc.radius.i <- loc.buff2
    } else {
      stop(
        "Unsupported radius extent for ",
        meth.gee$Label[i],
        ": ",
        meth.gee$RadiusExtent[i],
        "."
      )
    }

    loc.radius.i$yearrd <- dt[
      data.table::J(loc.radius.i$year),
      roll = "nearest"
    ]$val
  }

  #6. Set up to loop through years----
  loc.j <- vector("list", length(years.gee))
  for (j in seq_along(years.gee)) {
    loc.n.yr <- dplyr::filter(loc.n.i, yearrd == years.gee[j]) |>
      mutate(loop = ceiling(row_number() / 1000))

    if (meth.gee$Extraction[i] == "radius") {
      loc.radius.yr <- dplyr::filter(loc.radius.i, yearrd == years.gee[j]) |>
        mutate(loop = ceiling(row_number() / 1000))
    }

    if (nrow(loc.n.yr) > 0) {
      #7. Set up to loop through batches----
      n.batch <- max(loc.n.yr$loop)
      loc.k <- vector("list", n.batch)
      for (k in seq_len(n.batch)) {
        loc.n.loop <- dplyr::filter(loc.n.yr, loop == k)

        #8. Send points or polygons to GEE----
        if (meth.gee$Extraction[i] == "point") {
          point <- sf_as_ee(loc.n.loop)
        }

        if (meth.gee$Extraction[i] == "radius") {
          loc.radius.loop <- dplyr::filter(loc.radius.yr, loop == k)
          poly <- sf_as_ee(loc.radius.loop)
        }

        #9. Set start & end date for image filtering----
        start.k <- paste0(
          years.gee[j] + meth.gee$YearMatch[i],
          "-",
          meth.gee$GEEMonthMin[i],
          "-01"
        )

        if (meth.gee$GEEMonthMax[i] > meth.gee$GEEMonthMin[i]) {
          end.k <- paste0(
            years.gee[j] + meth.gee$YearMatch[i],
            "-",
            meth.gee$GEEMonthMax[i],
            "-28"
          )
        } else if (meth.gee$GEEMonthMax[i] < meth.gee$GEEMonthMin[i]) {
          end.k <- paste0(years.gee[j], "-", meth.gee$GEEMonthMax[i], "-28")
        } else {
          end.k <- paste0(
            years.gee[j] + meth.gee$YearMatch[i],
            "-",
            meth.gee$GEEMonthMax[i],
            "-28"
          )
        }

        #10. Get the image----
        img.i <- ee$ImageCollection(meth.gee$Link[i])$filter(ee$Filter$date(
          start.k,
          end.k
        ))$select(meth.gee$GEEBand[i])$mean()

        #11. Reduce point values----
        #Use the image instance method directly because rgee::ee_extract()
        #uses an obsolete Earth Engine reduceRegions(image=...) call.
        if (meth.gee$Extraction[i] == "point") {
          img.red <- img.i$reduceRegions(
            reducer = ee$Reducer$mean(),
            collection = point,
            scale = meth.gee$GEEScale[i]
          )
        }

        #12. Extract radius summaries----
        if (meth.gee$Extraction[i] == "radius") {
          if (meth.gee$RadiusFunction[i] == "mean") {
            img.red <- img.i$reduceRegions(
              reducer = ee$Reducer$mean(),
              collection = poly,
              scale = meth.gee$GEEScale[i]
            )
          } else if (meth.gee$RadiusFunction[i] == "mode") {
            img.red <- img.i$reduceRegions(
              reducer = ee$Reducer$mode(),
              collection = poly,
              scale = meth.gee$GEEScale[i]
            )
          } else {
            stop(
              "Unsupported radius function for ",
              meth.gee$Label[i],
              ": ",
              meth.gee$RadiusFunction[i],
              "."
            )
          }
        }

        #13. Retrieve the reduced feature properties directly from GEE----
        #Each batch contains at most 1000 features, so getInfo avoids the
        #Google Cloud Storage dependency while staying below the table limit.
        batch.file <- file.path(
          gee.match.dir,
          paste0(
            "03_NM5.1_data_covariates_GEE_match_",
            meth.gee$Label[i],
            "_",
            years.gee[j],
            "_",
            k,
            ".csv"
          )
        )

        batch.info <- rgee::ee_utils_py_to_r(img.red$getInfo())

        if (is.null(batch.info$features) || length(batch.info$features) == 0) {
          stop(
            "GEE returned no features for ",
            meth.gee$Label[i],
            ", year ",
            years.gee[j],
            ", batch ",
            k,
            "."
          )
        }

        loc.k[[k]] <- data.table::rbindlist(
          lapply(batch.info$features, function(feature) {
            as.list(feature$properties)
          }),
          fill = TRUE
        )

        if (!"id" %in% colnames(loc.k[[k]])) {
          stop(
            "GEE output is missing IDs for ",
            meth.gee$Label[i],
            ", year ",
            years.gee[j],
            ", batch ",
            k,
            "."
          )
        }

        batch.value.col <- ifelse(
          meth.gee$Extraction[i] == "point",
          "mean",
          meth.gee$RadiusFunction[i]
        )

        #A reducer property can be absent when every feature in a batch is
        #outside the image coverage. Retain those IDs with missing values.
        if (!batch.value.col %in% colnames(loc.k[[k]])) {
          loc.k[[k]][[batch.value.col]] <- NA_real_
        }

        write.csv(loc.k[[k]], file = batch.file, row.names = FALSE)

        print(paste0("Finished batch ", k, " of ", n.batch))
      }

      #14. Collapse batches for the year and retain the ID----
      loc.j[[j]] <- data.table::rbindlist(loc.k, fill = TRUE)

      if (meth.gee$Extraction[i] == "point") {
        if ("mean" %in% colnames(loc.j[[j]])) {
          value.col <- "mean"
        } else if (meth.gee$GEEBand[i] %in% colnames(loc.j[[j]])) {
          value.col <- meth.gee$GEEBand[i]
        } else {
          stop(
            "Could not identify the GEE point-value column for ",
            meth.gee$Label[i],
            "."
          )
        }

        data.table::setnames(loc.j[[j]], value.col, meth.gee$Label[i])
      }

      if (meth.gee$Extraction[i] == "radius") {
        value.col <- meth.gee$RadiusFunction[i]

        if (!value.col %in% colnames(loc.j[[j]])) {
          stop(
            "Could not find the ",
            value.col,
            " reducer output for ",
            meth.gee$Label[i],
            "."
          )
        }

        data.table::setnames(loc.j[[j]], value.col, meth.gee$Label[i])
      }

      loc.j[[j]] <- loc.j[[j]] |>
        dplyr::select(id, all_of(meth.gee$Label[i]))
    }

    print(paste0("Finished year ", j, " of ", length(years.gee)))
  }

  #15. Collapse data across years----
  loc.i <- data.table::rbindlist(loc.j, fill = TRUE) |>
    dplyr::select(id, all_of(meth.gee$Label[i]))

  if (any(is.na(loc.i$id))) {
    stop("GEE returned a missing ID for ", meth.gee$Label[i], ".")
  }

  if (anyDuplicated(loc.i$id) > 0) {
    stop("GEE returned duplicate IDs for ", meth.gee$Label[i], ".")
  }

  missing.ids <- setdiff(loc.gee$id, loc.i$id)
  if (length(missing.ids) > 0) {
    stop(
      meth.gee$Label[i],
      " did not return ",
      length(missing.ids),
      " expected location-year IDs. The incomplete layer was not joined."
    )
  }

  unexpected.ids <- setdiff(loc.i$id, loc.gee$id)
  if (length(unexpected.ids) > 0) {
    stop(
      meth.gee$Label[i],
      " returned ",
      length(unexpected.ids),
      " unexpected location-year IDs. The layer was not joined."
    )
  }

  #16. Replace any previous copy and join by ID----
  #This allows a completed layer to be rerun in the same R session without
  #creating .x and .y columns. Incomplete reruns stop above before replacement.
  layer.cols <- intersect(
    c(
      meth.gee$Label[i],
      paste0(meth.gee$Label[i], ".x"),
      paste0(meth.gee$Label[i], ".y")
    ),
    colnames(loc.gee)
  )

  loc.gee <- loc.gee |>
    dplyr::select(-any_of(layer.cols)) |>
    left_join(loc.i, by = "id", relationship = "one-to-one")

  if (nrow(loc.gee) != n.loc) {
    stop(
      "Joining ",
      meth.gee$Label[i],
      " changed the number of location-year rows."
    )
  }

  #17. Save a checkpoint after each layer----
  write.csv(loc.gee, file = gee.match.file, row.names = FALSE)

  print(paste0("FINISHED LAYER ", i, " of ", nrow(meth.gee)))
}

#18. Check final output----
missing.layers <- setdiff(meth.gee$Label, colnames(loc.gee))
if (length(missing.layers) > 0) {
  stop(
    "The final GEE-match object is missing layers: ",
    paste(missing.layers, collapse = ", "),
    "."
  )
}

suffix.cols <- grep("\\.[xy]$", colnames(loc.gee), value = TRUE)
if (length(suffix.cols) > 0) {
  stop(
    "The final GEE-match object contains unresolved join suffixes: ",
    paste(suffix.cols, collapse = ", "),
    "."
  )
}

if (anyDuplicated(colnames(loc.gee)) > 0) {
  stop("The final GEE-match object contains duplicate column names.")
}

#19. Save final output----
write.csv(loc.gee, file = gee.match.file, row.names = FALSE)
