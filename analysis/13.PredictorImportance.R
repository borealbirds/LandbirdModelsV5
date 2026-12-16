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
print("* Loading packages on master *")
library(tidyverse)
library(gbm)
library(parallel)

#2. Determine if on local or cluster----
cc <- FALSE

#3. Set nodes for local vs cluster----
if (cc) {
  cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
  if (is.na(cores) || cores < 1) {
    cores <- 48
  }
}
if (!cc) {
  cores <- 4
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

input <- file.path(root, "output", "5.0", "06_bootstraps")
output <- file.path(root, "output", "5.0", "13_predictor_importance")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

#6. Set partial-dependence options----
pd.resolution <- 100L
schema.version <- 1L

#7. Prepare predictor metadata----
predictor.lookup <- read.csv(
  file.path(
    root,
    "data",
    "Lookups",
    "covariate_metadata.csv"
  ),
  check.names = FALSE
) |>
  transmute(
    predictor = variable,
    predictor_class = class
  ) |>
  bind_rows(
    data.frame(
      predictor = c("Year", "Method"),
      predictor_class = c("Time", "Method")
    )
  ) |>
  distinct() |>
  mutate(predictor_key = tolower(predictor))

if (anyDuplicated(predictor.lookup$predictor_key)) {
  stop("V5 predictor metadata contains case-insensitive duplicate names.")
}

#8. Load packages on clusters----
print("* Loading packages on workers *")
tmpcl <- clusterEvalQ(cl, library(tidyverse))
tmpcl <- clusterEvalQ(cl, library(gbm))

#FUNCTIONS###########################

#1. Match native predictor names to V5 metadata----
match_predictor_metadata <- function(predictors, predictor.lookup) {
  metadata.rows <- match(
    tolower(predictors),
    predictor.lookup$predictor_key
  )

  if (anyNA(metadata.rows)) {
    missing.predictors <- unique(predictors[is.na(metadata.rows)])
    stop(
      "Missing predictor metadata for: ",
      paste(missing.predictors, collapse = ", ")
    )
  }

  data.frame(
    predictor = predictor.lookup$predictor[metadata.rows],
    predictor_class = predictor.lookup$predictor_class[metadata.rows],
    stringsAsFactors = FALSE
  )
}

#2. Extract bootstrap-level predictor importance----
extract_model_importance <- function(
  b.list,
  spp.i,
  bcr.i,
  predictor.lookup
) {
  native.predictors <- unique(unlist(
    lapply(b.list, function(fit) fit$var.names),
    use.names = FALSE
  ))

  importance <- lapply(seq_along(b.list), function(boot.i) {
    fit.i <- b.list[[boot.i]]
    importance.i <- summary(fit.i, plotit = FALSE)

    if (!all(c("var", "rel.inf") %in% names(importance.i))) {
      stop("Unexpected GBM importance columns for ", spp.i, "_", bcr.i)
    }

    total.importance <- sum(importance.i$rel.inf, na.rm = TRUE)

    if (!is.finite(total.importance) || total.importance <= 0) {
      stop(
        "Non-positive total importance for bootstrap ",
        boot.i,
        " in ",
        spp.i,
        "_",
        bcr.i
      )
    }

    data.frame(
      boot = as.integer(boot.i),
      native_predictor = as.character(importance.i$var),
      rel.inf = importance.i$rel.inf / total.importance * 100,
      stringsAsFactors = FALSE
    )
  }) |>
    bind_rows()

  importance <- expand_grid(
    boot = seq_along(b.list),
    native_predictor = native.predictors
  ) |>
    left_join(importance, by = c("boot", "native_predictor")) |>
    mutate(
      boot = as.integer(boot),
      rel.inf = replace_na(rel.inf, 0)
    )

  importance.metadata <- match_predictor_metadata(
    importance$native_predictor,
    predictor.lookup
  )

  importance <- importance |>
    mutate(
      spp = spp.i,
      bcr = bcr.i,
      predictor = importance.metadata$predictor,
      predictor_class = importance.metadata$predictor_class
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

  duplicate.rows <- importance |>
    count(spp, bcr, boot, predictor) |>
    dplyr::filter(n > 1)

  if (nrow(duplicate.rows) > 0) {
    stop("Duplicate predictor-importance rows for ", spp.i, "_", bcr.i)
  }

  invalid.totals <- importance |>
    group_by(spp, bcr, boot) |>
    summarize(total = sum(rel.inf), .groups = "drop") |>
    dplyr::filter(abs(total - 100) > 1e-8)

  if (nrow(invalid.totals) > 0) {
    stop(
      "Relative influence does not sum to 100 for every bootstrap in ",
      spp.i,
      "_",
      bcr.i
    )
  }

  return(importance)
}

#3. Extract one native partial-dependence curve----
extract_native_curve <- function(fit.i, predictor.i, boot.i, pd.resolution) {
  predictor.index <- match(predictor.i, fit.i$var.names)

  if (is.na(predictor.index)) {
    stop("Predictor not found in bootstrap model: ", predictor.i)
  }

  predictor.levels <- fit.i$var.levels[[predictor.index]]
  curve.resolution <- pd.resolution

  if (
    tolower(predictor.i) == "year" &&
      is.numeric(predictor.levels)
  ) {
    year.bounds <- range(predictor.levels, na.rm = TRUE)
    curve.resolution <- max(
      1L,
      as.integer(round(diff(year.bounds))) + 1L
    )
  }

  curve.i <- plot.gbm(
    fit.i,
    i.var = predictor.index,
    type = "link",
    return.grid = TRUE,
    continuous.resolution = curve.resolution
  )

  covariate.type <- if (is.factor(curve.i[[1]])) {
    "categorical"
  } else {
    "continuous"
  }

  if (anyNA(curve.i[[1]]) || any(!is.finite(curve.i$y))) {
    stop(
      "Non-finite partial-dependence values for bootstrap ",
      boot.i,
      ", predictor ",
      predictor.i
    )
  }

  return(list(
    boot = as.integer(boot.i),
    covariate_type = covariate.type,
    x = curve.i[[1]],
    y = as.numeric(curve.i$y)
  ))
}

#4. Align and center one predictor across bootstraps----
align_predictor_curves <- function(
  native.curves,
  native.predictor,
  spp.i,
  bcr.i,
  predictor.lookup,
  pd.resolution
) {
  curve.types <- unique(vapply(
    native.curves,
    function(curve.i) curve.i$covariate_type,
    character(1)
  ))

  if (length(curve.types) != 1) {
    stop(
      "Inconsistent predictor types for ",
      native.predictor,
      " in ",
      spp.i,
      "_",
      bcr.i
    )
  }

  covariate.type <- curve.types[[1]]

  if (covariate.type == "continuous") {
    curve.bounds <- do.call(
      rbind,
      lapply(native.curves, function(curve.i) {
        range(as.numeric(curve.i$x), na.rm = TRUE)
      })
    )

    common.lower <- max(curve.bounds[, 1])
    common.upper <- min(curve.bounds[, 2])

    if (common.lower > common.upper) {
      stop(
        "No common partial-dependence range for ",
        native.predictor,
        " in ",
        spp.i,
        "_",
        bcr.i
      )
    }

    if (tolower(native.predictor) == "year") {
      common.lower <- ceiling(common.lower)
      common.upper <- floor(common.upper)

      if (common.lower > common.upper) {
        stop("No common integer years for ", spp.i, "_", bcr.i)
      }

      common.grid <- seq(common.lower, common.upper, by = 1)
    } else if (common.lower == common.upper) {
      common.grid <- common.lower
    } else {
      common.grid <- seq(
        common.lower,
        common.upper,
        length.out = pd.resolution
      )
    }

    aligned.curves <- lapply(native.curves, function(curve.i) {
      curve.data <- data.frame(
        x = as.numeric(curve.i$x),
        y = curve.i$y
      ) |>
        group_by(x) |>
        summarize(y = mean(y), .groups = "drop") |>
        arrange(x)

      if (nrow(curve.data) == 1) {
        aligned.y <- rep(curve.data$y, length(common.grid))
      } else {
        aligned.y <- approx(
          x = curve.data$x,
          y = curve.data$y,
          xout = common.grid,
          rule = 2,
          ties = mean
        )$y
      }

      list(
        boot = curve.i$boot,
        x = common.grid,
        y = aligned.y
      )
    })
  } else {
    curve.levels <- lapply(
      native.curves,
      function(curve.i) as.character(curve.i$x)
    )
    common.grid <- Reduce(intersect, curve.levels)

    if (length(common.grid) == 0) {
      stop(
        "No common categorical levels for ",
        native.predictor,
        " in ",
        spp.i,
        "_",
        bcr.i
      )
    }

    aligned.curves <- lapply(native.curves, function(curve.i) {
      curve.x <- as.character(curve.i$x)
      grid.rows <- match(common.grid, curve.x)

      if (anyNA(grid.rows)) {
        stop(
          "Could not align categorical levels for ",
          native.predictor,
          " in ",
          spp.i,
          "_",
          bcr.i
        )
      }

      list(
        boot = curve.i$boot,
        x = common.grid,
        y = curve.i$y[grid.rows]
      )
    })
  }

  predictor.metadata <- match_predictor_metadata(
    native.predictor,
    predictor.lookup
  )

  partial.dependence <- lapply(aligned.curves, function(curve.i) {
    centered.y <- curve.i$y - mean(curve.i$y)

    data.frame(
      spp = spp.i,
      bcr = bcr.i,
      boot = curve.i$boot,
      predictor = predictor.metadata$predictor,
      predictor_class = predictor.metadata$predictor_class,
      covariate_type = covariate.type,
      grid_index = seq_along(curve.i$x),
      covariate_value = as.character(curve.i$x),
      pd_link = curve.i$y,
      pd_centered = centered.y,
      stringsAsFactors = FALSE
    )
  }) |>
    bind_rows()

  return(partial.dependence)
}

#5. Extract all partial-dependence curves for one model file----
extract_model_partial_dependence <- function(
  b.list,
  spp.i,
  bcr.i,
  predictor.lookup,
  pd.resolution
) {
  native.predictors <- unique(unlist(
    lapply(b.list, function(fit.i) fit.i$var.names),
    use.names = FALSE
  ))

  partial.dependence <- lapply(native.predictors, function(native.predictor) {
    bootstrap.rows <- which(vapply(
      b.list,
      function(fit.i) native.predictor %in% fit.i$var.names,
      logical(1)
    ))

    native.curves <- lapply(bootstrap.rows, function(boot.i) {
      extract_native_curve(
        fit.i = b.list[[boot.i]],
        predictor.i = native.predictor,
        boot.i = boot.i,
        pd.resolution = pd.resolution
      )
    })

    align_predictor_curves(
      native.curves = native.curves,
      native.predictor = native.predictor,
      spp.i = spp.i,
      bcr.i = bcr.i,
      predictor.lookup = predictor.lookup,
      pd.resolution = pd.resolution
    )
  }) |>
    bind_rows() |>
    arrange(predictor, boot, grid_index) |>
    as.data.frame()

  duplicate.rows <- partial.dependence |>
    count(spp, bcr, boot, predictor, grid_index) |>
    dplyr::filter(n > 1)

  if (nrow(duplicate.rows) > 0) {
    stop("Duplicate partial-dependence rows for ", spp.i, "_", bcr.i)
  }

  invalid.centers <- partial.dependence |>
    group_by(spp, bcr, boot, predictor) |>
    summarize(center = mean(pd_centered), .groups = "drop") |>
    dplyr::filter(!is.finite(center) | abs(center) > 1e-10)

  if (nrow(invalid.centers) > 0) {
    stop("Partial-dependence curves were not centered for ", spp.i, "_", bcr.i)
  }

  return(partial.dependence)
}

#6. Extract and save one species-region product----
brt_products <- function(i) {
  spp.i <- loop$spp[i]
  bcr.i <- loop$bcr[i]
  model.path <- loop$path[i]
  output.dir <- file.path(output, spp.i)
  output.path <- file.path(output.dir, paste0(spp.i, "_", bcr.i, ".rds"))

  product.i <- try(
    {
      model.env <- new.env(parent = emptyenv())
      loaded.objects <- load(model.path, envir = model.env)

      if (!"b.list" %in% loaded.objects) {
        stop("Expected object `b.list` was not found.")
      }

      b.list <- model.env[["b.list"]]

      if (!is.list(b.list) || length(b.list) != 32) {
        stop("Expected 32 bootstrap models.")
      }

      null.bootstraps <- which(vapply(b.list, is.null, logical(1)))

      if (length(null.bootstraps) > 0) {
        stop(
          "NULL bootstrap models: ",
          paste(null.bootstraps, collapse = ", ")
        )
      }

      importance.i <- extract_model_importance(
        b.list = b.list,
        spp.i = spp.i,
        bcr.i = bcr.i,
        predictor.lookup = predictor.lookup
      )

      partial.i <- extract_model_partial_dependence(
        b.list = b.list,
        spp.i = spp.i,
        bcr.i = bcr.i,
        predictor.lookup = predictor.lookup,
        pd.resolution = pd.resolution
      )

      model.info <- file.info(model.path)

      out.i <- list(
        metadata = list(
          schema_version = schema.version,
          version = "v5",
          spp = spp.i,
          bcr = bcr.i,
          source_model = normalizePath(
            model.path,
            winslash = "/",
            mustWork = TRUE
          ),
          source_model_modified_utc = format(
            model.info$mtime,
            tz = "UTC",
            usetz = TRUE
          ),
          created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
          n_bootstraps = length(b.list),
          pd_resolution = pd.resolution,
          pd_scale = "link",
          pd_centering = "unweighted mean over common bootstrap grid",
          pd_common_grid = "intersection of bootstrap ranges or levels",
          pd_interpolation = "linear",
          gbm_version = as.character(utils::packageVersion("gbm"))
        ),
        predictor_importance = importance.i,
        partial_dependence = partial.i
      )

      dir.create(output.dir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(out.i, file = output.path, compress = "gzip")

      list(
        status = "SUCCESS",
        spp = spp.i,
        bcr = bcr.i,
        path = output.path,
        message = ""
      )
    },
    silent = TRUE
  )

  if (inherits(product.i, "try-error")) {
    if (file.exists(output.path)) {
      unlink(output.path)
    }

    return(list(
      status = "FAILED",
      spp = spp.i,
      bcr = bcr.i,
      path = model.path,
      message = as.character(product.i)
    ))
  }

  return(product.i)
}

#INVENTORY###########################

#1. Get the list of bootstrap models----
model.files <- list.files(
  input,
  pattern = "\\.RData$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(model.files) == 0) {
  stop("No bootstrap-model files were found in: ", input)
}

modelled <- data.frame(
  path = model.files,
  file = basename(model.files)
) |>
  separate(
    file,
    into = c("spp", "bcr", "filetype"),
    sep = "[_\\.]",
    remove = FALSE
  ) |>
  dplyr::select(path, spp, bcr)

duplicate.models <- modelled |>
  count(spp, bcr) |>
  dplyr::filter(n > 1)

if (nrow(duplicate.models) > 0) {
  stop("Multiple bootstrap-model files were found for a species-region.")
}

#2. Check which have been run----
done.files <- list.files(
  output,
  pattern = "\\.rds$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(done.files) > 0) {
  done <- data.frame(file = basename(done.files)) |>
    separate(
      file,
      into = c("spp", "bcr", "filetype"),
      sep = "[_\\.]",
      remove = FALSE
    ) |>
    dplyr::select(spp, bcr)
} else {
  done <- data.frame(
    spp = character(),
    bcr = character()
  )
}

#3. Make the todo list----
loop <- modelled |>
  anti_join(done, by = c("spp", "bcr")) |>
  arrange(spp, bcr)

#EXTRACT MODEL PRODUCTS##############

#1. Export objects to clusters----
tmpcl <- clusterExport(
  cl,
  c(
    "loop",
    "output",
    "pd.resolution",
    "schema.version",
    "predictor.lookup",
    "match_predictor_metadata",
    "extract_model_importance",
    "extract_native_curve",
    "align_predictor_curves",
    "extract_model_partial_dependence",
    "brt_products"
  )
)

#2. Run extraction in parallel----
print("* Extracting model products *")
if (nrow(loop) > 0) {
  products <- parLapply(cl, X = seq_len(nrow(loop)), fun = brt_products)

  statuses <- vapply(
    products,
    function(x) {
      if (is.list(x) && !is.null(x$status)) {
        x$status
      } else {
        "UNKNOWN_RESULT"
      }
    },
    character(1)
  )

  cat("* Model-product result summary *\n")
  print(table(statuses, useNA = "ifany"))

  failed <- products[statuses != "SUCCESS"]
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
            path = x$path,
            message = x$message,
            stringsAsFactors = FALSE
          )
        } else {
          data.frame(
            status = "UNKNOWN_RESULT",
            spp = NA_character_,
            bcr = NA_character_,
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

#CONCLUDE############################

#1. Close clusters----
print("* Shutting down clusters *")
stopCluster(cl)

if (cc) {
  q()
}
