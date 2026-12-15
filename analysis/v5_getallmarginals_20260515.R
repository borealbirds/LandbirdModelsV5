# Packages ----
library(tidyverse)
library(gbm)
library(foreach)
library(doParallel)

source(file.path("R", "release_config.R"))
config <- load_release_config()

BOOT_DIR = Sys.getenv(
  "BAM_BOOTSTRAP_DIR",
  unset = release_path(config, "bootstrap_input")
)

species = list.files(BOOT_DIR)

# Set up parallelization ----
ncores = as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK")) * as.numeric(Sys.getenv("SLURM_NTASKS_PER_NODE"))
if (is.na(ncores)) ncores = 1
registerDoParallel(cores = ncores)

# Get the names of all covariates used in the models ----
all_cov_names = foreach(sp = species, .packages = c("gbm", "tidyverse")) %dopar% {
  
  species_files = list.files(file.path(BOOT_DIR, sp), full.names = TRUE)
  
  each_model_cov_names = lapply(species_files, function(ff) {
    load(ff) # reads in a gbm object called b.list
    lapply(b.list, `[[`, "var.names")
  })
  
  unique(each_model_cov_names)
  
}

unq_cov_names = unique(unlist(all_cov_names))

message("All covariates: [", paste0(seq_along(unq_cov_names), ": ", unq_cov_names, collapse = ", "), "]")

# I don't know if this is really necessary but can never be too careful with this stuff
stopImplicitCluster()
registerDoParallel(cores = ncores)

MARG_DIR = Sys.getenv(
  "BAM_MARGINAL_EFFECTS_DIR",
  unset = release_path(config, "marginal_effects_output")
)
if (!dir.exists(MARG_DIR)) dir.create(MARG_DIR)

all_species_bcr_files = list.files(BOOT_DIR, full.names = TRUE, recursive = TRUE, pattern = "(?i)\\.Rdata")

foreach(cov = unq_cov_names, .packages = c("gbm", "tidyverse")) %dopar% {
  
  all_model_info = lapply(all_species_bcr_files, function(ff) {

    this_bcr_name = str_split_i(ff, "(\\.|/|_)", -2)
    this_species_name = str_split_i(ff, "(\\.|/|_)", -3)
    
    message("beginning ", cov, " for ", this_species_name, " and ", this_bcr_name)
    load(ff)
    
    b_list_keep = which(sapply(b.list, function(fit) cov %in% fit$var.names))
    if (length(b_list_keep) == 0) return(data.frame())
    
    b_list_with_cov = b.list[b_list_keep]
    
    this_cov_marginals = do.call(rbind, lapply(seq_along(b_list_with_cov), function(b_ind) {
      
      fit = b_list_with_cov[[b_ind]]
      cov_ind = which(fit$var.names == cov)
      
      if (cov == "year") {
        year_bounds = range(fit$var.levels[[cov_ind]]) # get max and min year from data
        cont_res = diff(year_bounds) + 1 # number of years for which to get marginal effects
      } else {
        cont_res = 100 # default value for plot.gbm
      }
      
      plot(fit, i.var = cov_ind, return.grid = TRUE, continuous.resolution = cont_res) %>%
        mutate(species = this_species_name,
               bcr = this_bcr_name,
               bootstrap = b_list_keep[b_ind],
               y = as.numeric(scale(y, center = TRUE, scale = FALSE))) # so they're centered around 0 but magnitude in variation is still present
      
    }))
    
    names(this_cov_marginals)[1] = "x" # so each file has the same names and the below code works
    
    this_cov_marginals_final = this_cov_marginals %>%
      relocate(species, bcr, bootstrap, .before = x)
    
    this_cov_marginals_final
    
  })
  
  # bind all together for this covariate
  all_model_info_marginals = do.call(rbind, all_model_info)
  
  this_cov_dir = file.path(MARG_DIR, cov)
  if(!dir.exists(this_cov_dir)) dir.create(this_cov_dir)
  
  write_csv(
    all_model_info_marginals,
    file.path(this_cov_dir, product_name(config, "marginal_effects_file"))
  )
  
  0
  
}

stopImplicitCluster()
