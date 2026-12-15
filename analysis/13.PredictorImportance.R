# ---
# title: National Models 5.0 - predictor importance and partial dependence
# author: Elly Knight
# created: November 5, 2026
# updated: December 15, 2026
# ---

#NOTES################################

# This script extracts bootstrap-level predictor importance and partial
# dependence directly from the fitted landbird models. It preserves the native
# model-region identifiers and does not apply release decisions or
# distribution-stage region renaming.
#
# Each species-region output is saved as a single RDS object containing the
# predictor-importance table, centered link-scale partial-dependence curves,
# and extraction metadata. Continuous curves are aligned to a common grid over
# the range shared by the available bootstrap models before they are centered.
#
# The species-region objects are the source of truth for 14.Summarize.R and
# downstream distribution products.

#PREAMBLE############################

#1. Load packages----
library(tidyverse)
library(gbm)
library(parallel)

#2. Set paths----
root <- Sys.getenv(
  "BAM_ROOT",
  unset = "G:/Shared drives/BAM_NationalModels5"
)
input <- Sys.getenv(
  "BAM_BOOTSTRAP_DIR",
  unset = file.path(root, "output", "5.0", "06_bootstraps")
)
output <- Sys.getenv(
  "BAM_PREDICTOR_OUTPUT_DIR",
  unset = file.path(root, "output", "5.0", "13_predictor_importance")
)
manifest_file <- file.path(output, "bam_model_products_manifest_v5.csv")

if (!dir.exists(input)) {
  stop("Bootstrap-model directory not found: ", input)
}

dir.create(output, recursive = TRUE, showWarnings = FALSE)

#3. Set extraction options----
schema_version <- 1L

pd_resolution <- suppressWarnings(
  as.integer(Sys.getenv("BAM_PD_RESOLUTION", unset = "100"))
)

if (is.na(pd_resolution) || pd_resolution < 2) {
  stop("BAM_PD_RESOLUTION must be an integer of at least 2.")
}

overwrite <- tolower(
  Sys.getenv("BAM_OVERWRITE", unset = "false")
) %in% c("1", "true", "yes")

#4. Prepare predictor metadata----
predictor_lookup <- BAMexploreR::predictor_metadata |>
  dplyr::filter(version == "v5") |>
  dplyr::select(predictor, predictor_class) |>
  distinct() |>
  mutate(predictor_key = tolower(predictor))

if (anyDuplicated(predictor_lookup$predictor_key)) {
  stop("V5 predictor metadata contains case-insensitive duplicate names.")
}

#INDEX MODEL FILES###################

#1. Parse one model-file name----
parse_model_file <- function(model_file) {
  file_stem <- tools::file_path_sans_ext(basename(model_file))
  file_parts <- strsplit(file_stem, "_", fixed = TRUE)[[1]]

  if (length(file_parts) < 2) {
    stop("Could not parse species and region from: ", model_file)
  }

  data.frame(
    model_file = model_file,
    spp = file_parts[length(file_parts) - 1],
    bcr = file_parts[length(file_parts)],
    stringsAsFactors = FALSE
  )
}

#2. Index model files and outputs----
model_files <- list.files(
  input,
  pattern = "\\.RData$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(model_files) == 0) {
  stop("No bootstrap-model files were found in: ", input)
}

model_index <- lapply(model_files, parse_model_file) |>
  bind_rows() |>
  arrange(spp, bcr) |>
  mutate(
    output_file = file.path(output, spp, paste0(spp, "_", bcr, ".rds"))
  )

duplicate_models <- model_index |>
  count(spp, bcr) |>
  dplyr::filter(n > 1)

if (nrow(duplicate_models) > 0) {
  stop("Multiple bootstrap-model files were found for a species-region.")
}

invisible(lapply(
  unique(dirname(model_index$output_file)),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

model_tasks <- lapply(
  seq_len(nrow(model_index)),
  function(i) as.list(model_index[i, , drop = FALSE])
)

#EXTRACTION FUNCTIONS################

#1. Match native predictor names to V5 metadata----
match_predictor_metadata <- function(predictors, predictor_lookup) {
  metadata_rows <- match(
    tolower(predictors),
    predictor_lookup$predictor_key
  )

  if (anyNA(metadata_rows)) {
    missing_predictors <- unique(predictors[is.na(metadata_rows)])
    stop(
      "Missing predictor metadata for: ",
      paste(missing_predictors, collapse = ", ")
    )
  }

  data.frame(
    predictor = predictor_lookup$predictor[metadata_rows],
    predictor_class = predictor_lookup$predictor_class[metadata_rows],
    stringsAsFactors = FALSE
  )
}

#2. Extract bootstrap-level predictor importance----
extract_model_importance <- function(
    b.list,
    spp,
    bcr,
    predictor_lookup
) {
  native_predictors <- unique(unlist(
    lapply(b.list, function(fit) fit$var.names),
    use.names = FALSE
  ))

  importance <- lapply(seq_along(b.list), function(boot) {
    fit <- b.list[[boot]]
    fit_importance <- summary(fit, plotit = FALSE)

    if (!all(c("var", "rel.inf") %in% names(fit_importance))) {
      stop("Unexpected GBM importance columns for ", spp, "_", bcr)
    }

    total_importance <- sum(fit_importance$rel.inf, na.rm = TRUE)

    if (!is.finite(total_importance) || total_importance <= 0) {
      stop(
        "Non-positive total importance for bootstrap ",
        boot,
        " in ",
        spp,
        "_",
        bcr
      )
    }

    data.frame(
      boot = as.integer(boot),
      native_predictor = as.character(fit_importance$var),
      rel.inf = fit_importance$rel.inf / total_importance * 100,
      stringsAsFactors = FALSE
    )
  }) |>
    bind_rows()

  importance <- expand_grid(
    boot = seq_along(b.list),
    native_predictor = native_predictors
  ) |>
    left_join(importance, by = c("boot", "native_predictor")) |>
    mutate(
      boot = as.integer(boot),
      rel.inf = replace_na(rel.inf, 0)
    )

  importance_metadata <- match_predictor_metadata(
    importance$native_predictor,
    predictor_lookup
  )

  importance <- importance |>
    mutate(
      spp = spp,
      bcr = bcr,
      predictor = importance_metadata$predictor,
      predictor_class = importance_metadata$predictor_class
    ) |>
    dplyr::select(
      spp,
      bcr,
      boot,
      predictor,
      predictor_class,
      rel.inf
    ) |>
    arrange(boot, desc(rel.inf), predictor) |>
    as.data.frame()

  duplicate_rows <- importance |>
    count(spp, bcr, boot, predictor) |>
    dplyr::filter(n > 1)

  if (nrow(duplicate_rows) > 0) {
    stop("Duplicate predictor-importance rows for ", spp, "_", bcr)
  }

  invalid_totals <- importance |>
    group_by(spp, bcr, boot) |>
    summarize(total = sum(rel.inf), .groups = "drop") |>
    dplyr::filter(abs(total - 100) > 1e-8)

  if (nrow(invalid_totals) > 0) {
    stop(
      "Relative influence does not sum to 100 for every bootstrap in ",
      spp,
      "_",
      bcr
    )
  }

  importance
}

#3. Extract one native partial-dependence curve----
extract_native_curve <- function(fit, predictor, boot, pd_resolution) {
  predictor_index <- match(predictor, fit$var.names)

  if (is.na(predictor_index)) {
    stop("Predictor not found in bootstrap model: ", predictor)
  }

  predictor_levels <- fit$var.levels[[predictor_index]]
  curve_resolution <- pd_resolution

  if (
    tolower(predictor) == "year" &&
      is.numeric(predictor_levels)
  ) {
    year_bounds <- range(predictor_levels, na.rm = TRUE)
    curve_resolution <- max(
      1L,
      as.integer(round(diff(year_bounds))) + 1L
    )
  }

  curve <- plot.gbm(
    fit,
    i.var = predictor_index,
    type = "link",
    return.grid = TRUE,
    continuous.resolution = curve_resolution
  )

  covariate_type <- if (is.factor(curve[[1]])) {
    "categorical"
  } else {
    "continuous"
  }

  if (anyNA(curve[[1]]) || any(!is.finite(curve$y))) {
    stop(
      "Non-finite partial-dependence values for bootstrap ",
      boot,
      ", predictor ",
      predictor
    )
  }

  list(
    boot = as.integer(boot),
    covariate_type = covariate_type,
    x = curve[[1]],
    y = as.numeric(curve$y)
  )
}

#4. Align and center one predictor across bootstraps----
align_predictor_curves <- function(
    native_curves,
    native_predictor,
    spp,
    bcr,
    predictor_lookup,
    pd_resolution
) {
  curve_types <- unique(vapply(
    native_curves,
    function(curve) curve$covariate_type,
    character(1)
  ))

  if (length(curve_types) != 1) {
    stop(
      "Inconsistent predictor types for ",
      native_predictor,
      " in ",
      spp,
      "_",
      bcr
    )
  }

  covariate_type <- curve_types[[1]]

  if (covariate_type == "continuous") {
    curve_bounds <- do.call(rbind, lapply(native_curves, function(curve) {
      range(as.numeric(curve$x), na.rm = TRUE)
    }))

    common_lower <- max(curve_bounds[, 1])
    common_upper <- min(curve_bounds[, 2])

    if (common_lower > common_upper) {
      stop(
        "No common partial-dependence range for ",
        native_predictor,
        " in ",
        spp,
        "_",
        bcr
      )
    }

    if (tolower(native_predictor) == "year") {
      common_lower <- ceiling(common_lower)
      common_upper <- floor(common_upper)

      if (common_lower > common_upper) {
        stop("No common integer years for ", spp, "_", bcr)
      }

      common_grid <- seq(common_lower, common_upper, by = 1)
    } else if (common_lower == common_upper) {
      common_grid <- common_lower
    } else {
      common_grid <- seq(
        common_lower,
        common_upper,
        length.out = pd_resolution
      )
    }

    aligned_curves <- lapply(native_curves, function(curve) {
      curve_data <- data.frame(
        x = as.numeric(curve$x),
        y = curve$y
      ) |>
        group_by(x) |>
        summarize(y = mean(y), .groups = "drop") |>
        arrange(x)

      if (nrow(curve_data) == 1) {
        aligned_y <- rep(curve_data$y, length(common_grid))
      } else {
        aligned_y <- approx(
          x = curve_data$x,
          y = curve_data$y,
          xout = common_grid,
          rule = 2,
          ties = mean
        )$y
      }

      list(
        boot = curve$boot,
        x = common_grid,
        y = aligned_y
      )
    })
  } else {
    curve_levels <- lapply(
      native_curves,
      function(curve) as.character(curve$x)
    )
    common_grid <- Reduce(intersect, curve_levels)

    if (length(common_grid) == 0) {
      stop(
        "No common categorical levels for ",
        native_predictor,
        " in ",
        spp,
        "_",
        bcr
      )
    }

    aligned_curves <- lapply(native_curves, function(curve) {
      curve_x <- as.character(curve$x)
      grid_rows <- match(common_grid, curve_x)

      if (anyNA(grid_rows)) {
        stop(
          "Could not align categorical levels for ",
          native_predictor,
          " in ",
          spp,
          "_",
          bcr
        )
      }

      list(
        boot = curve$boot,
        x = common_grid,
        y = curve$y[grid_rows]
      )
    })
  }

  predictor_metadata <- match_predictor_metadata(
    native_predictor,
    predictor_lookup
  )

  partial_dependence <- lapply(aligned_curves, function(curve) {
    centered_y <- curve$y - mean(curve$y)

    data.frame(
      spp = spp,
      bcr = bcr,
      boot = curve$boot,
      predictor = predictor_metadata$predictor,
      predictor_class = predictor_metadata$predictor_class,
      covariate_type = covariate_type,
      grid_index = seq_along(curve$x),
      covariate_value = as.character(curve$x),
      pd_link = curve$y,
      pd_centered = centered_y,
      stringsAsFactors = FALSE
    )
  }) |>
    bind_rows()

  partial_dependence
}

#5. Extract all partial-dependence curves for one model file----
extract_model_partial_dependence <- function(
    b.list,
    spp,
    bcr,
    predictor_lookup,
    pd_resolution
) {
  native_predictors <- unique(unlist(
    lapply(b.list, function(fit) fit$var.names),
    use.names = FALSE
  ))

  partial_dependence <- lapply(native_predictors, function(native_predictor) {
    bootstrap_rows <- which(vapply(
      b.list,
      function(fit) native_predictor %in% fit$var.names,
      logical(1)
    ))

    native_curves <- lapply(bootstrap_rows, function(boot) {
      extract_native_curve(
        fit = b.list[[boot]],
        predictor = native_predictor,
        boot = boot,
        pd_resolution = pd_resolution
      )
    })

    align_predictor_curves(
      native_curves = native_curves,
      native_predictor = native_predictor,
      spp = spp,
      bcr = bcr,
      predictor_lookup = predictor_lookup,
      pd_resolution = pd_resolution
    )
  }) |>
    bind_rows() |>
    arrange(predictor, boot, grid_index) |>
    as.data.frame()

  duplicate_rows <- partial_dependence |>
    count(spp, bcr, boot, predictor, grid_index) |>
    dplyr::filter(n > 1)

  if (nrow(duplicate_rows) > 0) {
    stop("Duplicate partial-dependence rows for ", spp, "_", bcr)
  }

  invalid_centers <- partial_dependence |>
    group_by(spp, bcr, boot, predictor) |>
    summarize(center = mean(pd_centered), .groups = "drop") |>
    dplyr::filter(!is.finite(center) | abs(center) > 1e-10)

  if (nrow(invalid_centers) > 0) {
    stop("Partial-dependence curves were not centered for ", spp, "_", bcr)
  }

  partial_dependence
}

#6. Check whether an existing species-region product is current----
check_existing_product <- function(
    model_file,
    output_file,
    schema_version,
    pd_resolution,
    overwrite
) {
  if (overwrite || !file.exists(output_file)) {
    return(NULL)
  }

  if (file.info(output_file)$mtime < file.info(model_file)$mtime) {
    return(NULL)
  }

  product <- tryCatch(
    readRDS(output_file),
    error = function(e) NULL
  )

  if (
    is.null(product) ||
      !is.list(product) ||
      !all(
        c("metadata", "predictor_importance", "partial_dependence") %in%
          names(product)
      ) ||
      !identical(
        as.integer(product$metadata$schema_version),
        as.integer(schema_version)
      ) ||
      !identical(
        as.integer(product$metadata$pd_resolution),
        as.integer(pd_resolution)
      )
  ) {
    return(NULL)
  }

  product
}

#7. Save one species-region product atomically----
save_model_product <- function(product, output_file) {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

  temporary_file <- tempfile(
    pattern = paste0(basename(output_file), "."),
    tmpdir = dirname(output_file),
    fileext = ".tmp"
  )

  on.exit({
    if (file.exists(temporary_file)) {
      unlink(temporary_file)
    }
  }, add = TRUE)

  saveRDS(product, file = temporary_file, compress = "gzip")

  moved <- file.rename(temporary_file, output_file)

  if (!moved) {
    copied <- file.copy(
      from = temporary_file,
      to = output_file,
      overwrite = TRUE
    )

    if (!copied) {
      stop("Could not replace output file: ", output_file)
    }

    unlink(temporary_file)
  }

  invisible(output_file)
}

#8. Extract and save one species-region product----
process_model <- function(
    task,
    predictor_lookup,
    schema_version,
    pd_resolution,
    overwrite
) {
  existing_product <- check_existing_product(
    model_file = task$model_file,
    output_file = task$output_file,
    schema_version = schema_version,
    pd_resolution = pd_resolution,
    overwrite = overwrite
  )

  if (!is.null(existing_product)) {
    return(data.frame(
      spp = task$spp,
      bcr = task$bcr,
      model_file = task$model_file,
      output_file = task$output_file,
      status = "SKIPPED",
      n_importance_rows = nrow(existing_product$predictor_importance),
      n_partial_dependence_rows = nrow(existing_product$partial_dependence),
      error = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  model_env <- new.env(parent = emptyenv())
  loaded_objects <- load(task$model_file, envir = model_env)

  if (!"b.list" %in% loaded_objects) {
    stop("Expected object `b.list` was not found in: ", task$model_file)
  }

  b.list <- model_env[["b.list"]]

  if (!is.list(b.list) || length(b.list) != 32) {
    stop("Expected 32 bootstrap models in: ", task$model_file)
  }

  null_bootstraps <- which(vapply(b.list, is.null, logical(1)))

  if (length(null_bootstraps) > 0) {
    stop(
      "NULL bootstrap models in ",
      task$model_file,
      ": ",
      paste(null_bootstraps, collapse = ", ")
    )
  }

  predictor_importance <- extract_model_importance(
    b.list = b.list,
    spp = task$spp,
    bcr = task$bcr,
    predictor_lookup = predictor_lookup
  )

  partial_dependence <- extract_model_partial_dependence(
    b.list = b.list,
    spp = task$spp,
    bcr = task$bcr,
    predictor_lookup = predictor_lookup,
    pd_resolution = pd_resolution
  )

  model_info <- file.info(task$model_file)

  product <- list(
    metadata = list(
      schema_version = schema_version,
      version = "v5",
      spp = task$spp,
      bcr = task$bcr,
      source_model = normalizePath(
        task$model_file,
        winslash = "/",
        mustWork = TRUE
      ),
      source_model_modified_utc = format(
        model_info$mtime,
        tz = "UTC",
        usetz = TRUE
      ),
      created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
      n_bootstraps = length(b.list),
      pd_resolution = pd_resolution,
      pd_scale = "link",
      pd_centering = "unweighted mean over common bootstrap grid",
      pd_common_grid = "intersection of bootstrap ranges or levels",
      pd_interpolation = "linear",
      gbm_version = as.character(utils::packageVersion("gbm"))
    ),
    predictor_importance = predictor_importance,
    partial_dependence = partial_dependence
  )

  save_model_product(product, task$output_file)

  data.frame(
    spp = task$spp,
    bcr = task$bcr,
    model_file = task$model_file,
    output_file = task$output_file,
    status = "SUCCESS",
    n_importance_rows = nrow(predictor_importance),
    n_partial_dependence_rows = nrow(partial_dependence),
    error = NA_character_,
    stringsAsFactors = FALSE
  )
}

#9. Capture model-level failures without discarding completed outputs----
process_model_safe <- function(
    task,
    predictor_lookup,
    schema_version,
    pd_resolution,
    overwrite
) {
  tryCatch(
    process_model(
      task = task,
      predictor_lookup = predictor_lookup,
      schema_version = schema_version,
      pd_resolution = pd_resolution,
      overwrite = overwrite
    ),
    error = function(e) {
      data.frame(
        spp = task$spp,
        bcr = task$bcr,
        model_file = task$model_file,
        output_file = task$output_file,
        status = "FAILED",
        n_importance_rows = NA_integer_,
        n_partial_dependence_rows = NA_integer_,
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    }
  )
}

#EXTRACT MODEL PRODUCTS##############

#1. Set worker count----
worker_value <- Sys.getenv(
  "BAM_N_WORKERS",
  unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "5")
)
n_workers <- suppressWarnings(as.integer(worker_value))

if (is.na(n_workers) || n_workers < 1) {
  stop("BAM_N_WORKERS must be a positive integer.")
}

n_workers <- min(n_workers, length(model_tasks))

cat(
  "* Extracting", length(model_tasks),
  "species-region model products with", n_workers, "workers *\n"
)

#2. Extract files in parallel----
if (n_workers > 1) {
  cl <- makePSOCKcluster(n_workers, type = "PSOCK")

  extraction_results <- tryCatch(
    {
      invisible(clusterEvalQ(cl, {
        library(tidyverse)
        library(gbm)
      }))
      clusterExport(
        cl,
        c(
          "match_predictor_metadata",
          "extract_model_importance",
          "extract_native_curve",
          "align_predictor_curves",
          "extract_model_partial_dependence",
          "check_existing_product",
          "save_model_product",
          "process_model",
          "process_model_safe",
          "predictor_lookup",
          "schema_version",
          "pd_resolution",
          "overwrite"
        )
      )
      parLapplyLB(
        cl,
        model_tasks,
        process_model_safe,
        predictor_lookup = predictor_lookup,
        schema_version = schema_version,
        pd_resolution = pd_resolution,
        overwrite = overwrite
      )
    },
    finally = stopCluster(cl)
  )
} else {
  extraction_results <- lapply(
    model_tasks,
    process_model_safe,
    predictor_lookup = predictor_lookup,
    schema_version = schema_version,
    pd_resolution = pd_resolution,
    overwrite = overwrite
  )
}

extraction_manifest <- extraction_results |>
  bind_rows() |>
  arrange(spp, bcr)

rm(extraction_results)
gc()

#VALIDATE AND SAVE###################

#1. Save the extraction manifest----
readr::write_csv(extraction_manifest, manifest_file, na = "")

#2. Report and stop on model-level failures----
print(table(extraction_manifest$status, useNA = "ifany"))

failed_models <- extraction_manifest |>
  dplyr::filter(status == "FAILED")

if (nrow(failed_models) > 0) {
  failure_messages <- paste0(
    failed_models$spp,
    "_",
    failed_models$bcr,
    ": ",
    failed_models$error
  )

  stop(
    nrow(failed_models),
    " species-region products failed. First failures: ",
    paste(head(failure_messages, 10), collapse = " | ")
  )
}

#3. Confirm that every indexed model has a product----
missing_products <- extraction_manifest |>
  dplyr::filter(!file.exists(output_file))

if (nrow(missing_products) > 0) {
  stop("One or more species-region output files are missing.")
}

print(paste("Model-product manifest saved to", manifest_file))
