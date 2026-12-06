### Title: Comparable Phenometric anchors
### Author: JT Miller

## Purpose: Use anchored years to project phenological niche into the unionized 
## distribution of A. hololeuca x P. emoryi, and quantify overlap by categories. 

library(terra)
library(tidyverse)
library(hypervolume)
library(tidyterra)
library(ggplot2)
library(patchwork)
library(parallel)
library(doParallel)

# Load hypervolumes (these really are just for housekeeping...)
hv_bee   <- readRDS("./outputs/rds-objects/a_holo_hv_w_p_emo_data.rds")
hv_plant <- readRDS("./outputs/rds-objects/p_emo_hv_w_a_holo_data.rds")

# Load scaled params so we can standardize the env data from G-space.
pooled_scale_params <- readRDS("./outputs/rds-objects/a_holo_x_psoro_emo_pooled_scaled_params.rds")
tmean_pheno_pca     <- readRDS("./outputs/rds-objects/a_holo_x_psoro_emo_pca.rds")

# env vars are the ones used for PCA builds, these need to match per host-plant x bee pair...
env_vars <- c(
  "mean_tmean_7d",
  "mean_tmean_30d_log",
  "mean_tmean_90d_log",
  "cum_prcp_90d_sqrt",
  "cum_prcp_180d_sqrt",
  "WTD_abs_sqrt",
  "sand",
  "clay",
  "cfvo",
  "silt"
)

# num of PC axes, all of A.holo x psoro ended up being 4
n_pcs <- 4

# function for projecting env data from the G-space into PC and scaling by our pooled params
project_to_pc_space <- function(env_mat_raw, env_vars,
                                scale_params, pca_obj, n_pcs) {
  scaled <- sweep(env_mat_raw[, env_vars, drop = FALSE], 2,
                  scale_params$center[env_vars], FUN = "-")
  scaled <- sweep(scaled, 2,
                  scale_params$scale[env_vars],  FUN = "/")
  pc_scores <- scaled %*% pca_obj$loadings[, 1:n_pcs]
  as.matrix(pc_scores)
}

# load sdms, these were modeled in a different project at 1x1km
a_holo_dist   <- rast("./data/Anthophora_hololeuca_SDM_PA.tif")
p_emoryi_dist <- rast("./data/Psorothamnus_emoryi_SDM_PA.tif")

# point to bootstrap path for hypervolumes created before
path_bee   <- "./Objects/anthophora_hololeuca_for_psorothamnus_emoryi_comp_bs/"
path_plant <- "./Objects/psorothamnus_emoryi_for_anthophora_hololeuca_comp_bs/"

message("Pre-loading bootstrap hypervolumes...")
hv_boots_bee   <- lapply(
  list.files(path_bee,   pattern = "\\.rds$", full.names = TRUE), readRDS
)
hv_boots_plant <- lapply(
  list.files(path_plant, pattern = "\\.rds$", full.names = TRUE), readRDS
)
message(sprintf("  Loaded %d bee bootstraps, %d plant bootstraps",
                length(hv_boots_bee), length(hv_boots_plant)))


# some sociopolitical boundaries for our resulting maps
polys <- rnaturalearth::ne_countries(
  country      = c("United States of America", "Mexico"),
  scale        = "large",
  returnclass  = "sf"
) %>% sf::st_transform(crs = crs(a_holo_dist))

## For the purposes of a class proj, these analyses take too long so Im reducing the resolution from 1km^2 -> 10km^2
message("Building 10km reference grid...")
# 10km template in the same CRS as a_holo_dist (Mollweide, metres) 
ref_10km <- rast(
  ext = ext(a_holo_dist),
  crs = crs(a_holo_dist),
  res = 10000
)

# Downscale the SDM distributions to 10km
a_holo_dist_10km   <- resample(a_holo_dist,   ref_10km, method = "max") # max here means any cell with 1 is 1, maybe not ideal but oh well
p_emoryi_dist_10km <- resample(p_emoryi_dist, ref_10km, method = "max")

# Create range zones of overlap between A. hololeuca x Psoro emo
message("Building range zones...")
p_emoryi_aligned <- project(p_emoryi_dist_10km, a_holo_dist_10km, method = "near")
range_identity <- ifel(a_holo_dist_10km == 1 & p_emoryi_aligned == 0, 1,
                       ifel(a_holo_dist_10km == 0 & p_emoryi_aligned == 1, 2,
                            ifel(a_holo_dist_10km == 1 & p_emoryi_aligned == 1, 3, NA)))
names(range_identity) <- "range_zone"
sympatry_mask <- ifel(range_identity == 3, 1, NA)
union_mask    <- ifel(!is.na(range_identity), 1, NA)

# Load in 1km^2 edaphic layers, and reduce resolution to 10km^2
message("Aligning edaphic layers...")
edaphic       <- list.files("./data/vars_30s_deserts_moll/",
                            full.names = TRUE)
edaphic       <- edaphic[grep("cfvo.tif|sand.tif|silt.tif|clay.tif|gwfan.tif", edaphic)]
edaphic_stack <- terra::rast(edaphic)

cfvo_moll <- resample(project(edaphic_stack[["cfvo"]], ref_10km, method = "average"),
                      ref_10km, method = "average")
sand_moll  <- resample(project(edaphic_stack[["sand"]], ref_10km, method = "average"),
                       ref_10km, method = "average")
silt_moll  <- resample(project(edaphic_stack[["silt"]], ref_10km, method = "average"),
                       ref_10km, method = "average")
clay_moll  <- resample(project(edaphic_stack[["clay"]], ref_10km, method = "average"),
                       ref_10km, method = "average")
wtd_moll   <- resample(project(edaphic_stack[["WTD"]],  ref_10km, method = "average"),
                       ref_10km, method = "average")

# Daymet functions: read in the precomputed 10x10km daymet layers for tmin, tmax, and precip
precomp_dir <- "./data/anthophora_hololeuca_range_daymet/"

load_rast_daymet <- function(base_dir, pattern, year) {
  year_dir  <- file.path(base_dir, as.character(year))
  all_files <- list.files(year_dir, pattern = pattern,
                          full.names = TRUE, recursive = FALSE)
  matched   <- sort(grep(as.character(year), all_files, value = TRUE))
  if (length(matched) == 0)
    stop("No precomputed files found for pattern '", pattern, # if things go wrong...
         "' in year ", year, " at: ", year_dir)
  rast(matched)
}

# Parse day of year function for reading files...
parse_doy <- function(r) {
  suppressWarnings(as.integer(sub("^[a-z]+_(\\d+)$", "\\1", names(r))))
}

# Project Geographic Conditions of the Year into Hypervolume function
# basically: use anchor to construct window and grab all of the cell's env data (windows mostly),
# then scale to match PCAs, then use a hypervolume inclusion test. Note that Im using a 'fast' 
# hypervolume inclusion test, as the more accurate expensive one is...very time consuming
# for pub. we will use the long one. 
project_year <- function(target_year, target_doy,
                         hv_bee, hv_plant,
                         hv_boots_bee, hv_boots_plant,
                         range_identity, union_mask, sympatry_mask,
                         cfvo_moll, sand_moll, silt_moll, clay_moll, wtd_moll,
                         pooled_scale_params, tmean_pheno_pca,
                         env_vars, n_pcs,
                         a_holo_dist,
                         ref_10km,
                         n_cores = 7 # works! I think
                         ) {
  
  message(sprintf("\n── Processing year %d | DOY %d ──", target_year, target_doy))
  
  # Load precropped daymet layers (much faster then my other full version)
  message("  Loading precomputed Daymet...")
  r_tmin <- load_rast_daymet(precomp_dir, "na_tmin", target_year)
  r_tmax <- load_rast_daymet(precomp_dir, "na_tmax", target_year)
  r_prcp <- load_rast_daymet(precomp_dir, "na_prcp", target_year)
  
  # parse Day Of Year
  doys_tmin <- parse_doy(r_tmin)
  doys_tmax <- parse_doy(r_tmax)
  doys_prcp <- parse_doy(r_prcp)
  
  # check if we need to go to the previous year to get an accurat climate window
  needs_prior <- target_doy < 180
  
  if (needs_prior) {
    message("  Loading prior year precomputed Daymet for window padding...")
    r_tmin_prev <- tryCatch(
      load_rast_daymet(precomp_dir, "na_tmin", target_year - 1),
      error = function(e) { warning("Could not load prior tmin"); NULL }
    )
    r_tmax_prev <- tryCatch(
      load_rast_daymet(precomp_dir, "na_tmax", target_year - 1),
      error = function(e) { warning("Could not load prior tmax"); NULL }
    )
    r_prcp_prev <- tryCatch(
      load_rast_daymet(precomp_dir, "na_prcp", target_year - 1),
      error = function(e) { warning("Could not load prior prcp"); NULL }
    )
  }
  
  # compute clim windows (refer to the daymet script...its alot)
  tmin_7d_idx <- which(doys_tmin >= max(1, target_doy - 6)  & doys_tmin <= target_doy)
  tmax_7d_idx <- which(doys_tmax >= max(1, target_doy - 6)  & doys_tmax <= target_doy)
  tmin_7d     <- r_tmin[[tmin_7d_idx]]
  tmax_7d     <- r_tmax[[tmax_7d_idx]]
  
  if (needs_prior && target_doy < 7 && !is.null(r_tmin_prev)) {
    shortfall <- 7 - length(tmin_7d_idx)
    prev_doys <- parse_doy(r_tmin_prev)
    prior_idx <- which(prev_doys >= (max(prev_doys) - shortfall + 1))
    tmin_7d   <- c(r_tmin_prev[[prior_idx]], tmin_7d)
    tmax_7d   <- c(r_tmax_prev[[prior_idx]], tmax_7d)
  }
  mean_tmean_7d_rast <- mean((tmin_7d + tmax_7d) / 2)
  
  tmin_30d_idx <- which(doys_tmin >= max(1, target_doy - 29) & doys_tmin <= target_doy)
  tmax_30d_idx <- which(doys_tmax >= max(1, target_doy - 29) & doys_tmax <= target_doy)
  tmin_30d     <- r_tmin[[tmin_30d_idx]]
  tmax_30d     <- r_tmax[[tmax_30d_idx]]
  
  if (needs_prior && target_doy < 30 && !is.null(r_tmin_prev)) {
    shortfall <- 30 - length(tmin_30d_idx)
    prev_doys <- parse_doy(r_tmin_prev)
    prior_idx <- which(prev_doys >= (max(prev_doys) - shortfall + 1))
    tmin_30d  <- c(r_tmin_prev[[prior_idx]], tmin_30d)
    tmax_30d  <- c(r_tmax_prev[[prior_idx]], tmax_30d)
  }
  mean_tmean_30d_rast <- mean((tmin_30d + tmax_30d) / 2)
  
  tmin_90d_idx <- which(doys_tmin >= max(1, target_doy - 89) & doys_tmin <= target_doy)
  tmax_90d_idx <- which(doys_tmax >= max(1, target_doy - 89) & doys_tmax <= target_doy)
  tmin_90d     <- r_tmin[[tmin_90d_idx]]
  tmax_90d     <- r_tmax[[tmax_90d_idx]]
  
  if (needs_prior && target_doy < 90 && !is.null(r_tmin_prev)) {
    shortfall <- 90 - length(tmin_90d_idx)
    prev_doys <- parse_doy(r_tmin_prev)
    prior_idx <- which(prev_doys >= (max(prev_doys) - shortfall + 1))
    tmin_90d  <- c(r_tmin_prev[[prior_idx]], tmin_90d)
    tmax_90d  <- c(r_tmax_prev[[prior_idx]], tmax_90d)
  }
  mean_tmean_90d_rast <- mean((tmin_90d + tmax_90d) / 2)
  
  prcp_90d_idx <- which(doys_prcp >= max(1, target_doy - 89) & doys_prcp <= target_doy)
  prcp_90d     <- r_prcp[[prcp_90d_idx]]
  
  if (needs_prior && target_doy < 90 && !is.null(r_prcp_prev)) {
    shortfall   <- 90 - length(prcp_90d_idx)
    prev_doys_p <- parse_doy(r_prcp_prev)
    prior_idx_p <- which(prev_doys_p >= (max(prev_doys_p) - shortfall + 1))
    prcp_90d    <- c(r_prcp_prev[[prior_idx_p]], prcp_90d)
  }
  cum_prcp_90d_rast <- sum(prcp_90d)
  
  prcp_180d_idx <- which(doys_prcp >= max(1, target_doy - 179) & doys_prcp <= target_doy)
  prcp_180d     <- r_prcp[[prcp_180d_idx]]
  
  if (needs_prior && target_doy < 180 && !is.null(r_prcp_prev)) {
    shortfall   <- 180 - length(prcp_180d_idx)
    prev_doys_p <- parse_doy(r_prcp_prev)
    prior_idx_p <- which(prev_doys_p >= (max(prev_doys_p) - shortfall + 1))
    prcp_180d   <- c(r_prcp_prev[[prior_idx_p]], prcp_180d)
  }
  cum_prcp_180d_rast <- sum(prcp_180d)
  
  # reproj in mollwiede
  message("  Reprojecting climate layers...")
  mean_tmean_7d_moll  <- project(mean_tmean_7d_rast,  ref_10km, method = "bilinear")
  mean_tmean_30d_moll <- project(mean_tmean_30d_rast, ref_10km, method = "bilinear")
  mean_tmean_90d_moll <- project(mean_tmean_90d_rast, ref_10km, method = "bilinear")
  cum_prcp_90d_moll   <- project(cum_prcp_90d_rast,   ref_10km, method = "bilinear")
  cum_prcp_180d_moll  <- project(cum_prcp_180d_rast,  ref_10km, method = "bilinear")
  
  # apply transformations for the species found in the hypervol script
  mean_tmean_30d_log_moll <- log1p(mean_tmean_30d_moll)
  mean_tmean_90d_log_moll <- log1p(mean_tmean_90d_moll)
  cum_prcp_90d_sqrt_moll  <- sqrt(cum_prcp_90d_moll)
  cum_prcp_180d_sqrt_moll <- sqrt(cum_prcp_180d_moll)
  wtd_abs_sqrt_moll       <- sqrt(abs(wtd_moll))
  
  # stack the env variables
  env_stack <- c(
    mean_tmean_7d_moll,
    mean_tmean_30d_log_moll,
    mean_tmean_90d_log_moll,
    cum_prcp_90d_sqrt_moll,
    cum_prcp_180d_sqrt_moll,
    wtd_abs_sqrt_moll,
    sand_moll,
    clay_moll,
    cfvo_moll,
    silt_moll
  )
  names(env_stack) <- env_vars
  env_stack_full <- mask(c(env_stack, range_identity), union_mask)
  
 # convert into df
  message("  Converting to data frame...")
  env_df <- as.data.frame(env_stack_full, xy = TRUE, na.rm = TRUE) %>%
    mutate(
      range_zone_label = case_when(
        range_zone == 1 ~ "Bee only",
        range_zone == 2 ~ "Plant only",
        range_zone == 3 ~ "Sympatry",
        TRUE            ~ NA_character_
      )
    )
  message(sprintf("  env_df rows after as.data.frame: %d", nrow(env_df)))
  message(sprintf("  NA summary in env_stack:"))
  print(global(env_stack_full, fun = "isNA"))
  
  # Project ENV variables as a matrix into the PC space
  message("  Projecting to PC space...")
  env_mat_raw <- as.matrix(env_df[, env_vars])
  env_mat_pc  <- project_to_pc_space(
    env_mat_raw, env_vars,
    pooled_scale_params, tmean_pheno_pca, n_pcs
  )
  message(sprintf("  env_mat_pc dims: %d x %d", nrow(env_mat_pc), ncol(env_mat_pc)))
  
  stopifnot(
    ncol(env_mat_pc) == ncol(hv_bee@Data),
    ncol(env_mat_pc) == ncol(hv_plant@Data)
  )
  
  # Run bootstrap inclusion test
  message("  Running bootstrap inclusion tests...")
  cl <- makeCluster(n_cores)
  clusterExport(cl, varlist = c("env_mat_pc"), envir = environment())
  clusterEvalQ(cl, library(hypervolume))
  
 
  bee_boot_list <- parLapply(cl, hv_boots_bee, function(hv_b) {
    hypervolume_inclusion_test(
      hv_b, env_mat_pc,
      fast.or.accurate = "accurate", # accurate is slower than fast method, but using the prob density estimate (which is better)
      reduction.factor = 0.2 # reduction factor: means the fraction of random points sampled from the hypervolumefor the stoch inclusion test. 1 will be necessary when we get to publication, reduced for speed here
    )
  })
  
  plant_boot_list <- parLapply(cl, hv_boots_plant, function(hv_b) {
    hypervolume_inclusion_test(
      hv_b, env_mat_pc,
      fast.or.accurate = "accurate",
      reduction.factor = 0.2
    )
  })
  
  stopCluster(cl)
  
  bee_boot_mat   <- do.call(cbind, bee_boot_list)
  plant_boot_mat <- do.call(cbind, plant_boot_list)
  
  prop_boot_overlap_all <- rowMeans(bee_boot_mat & plant_boot_mat)
  
  env_df <- env_df %>%
    mutate(
      prop_boot_bee     = rowMeans(bee_boot_mat),
      prop_boot_plant   = rowMeans(plant_boot_mat),
      prop_boot_overlap = case_when(
        range_zone == 3 ~ prop_boot_overlap_all,
        range_zone == 1 ~ prop_boot_bee,
        range_zone == 2 ~ prop_boot_plant,
        TRUE            ~ NA_real_
      ),
      in_bee_niche   = prop_boot_bee   > 0.5,
      in_plant_niche = prop_boot_plant > 0.5,
      geo_niche_class = case_when(
        range_zone == 3 &  in_bee_niche &  in_plant_niche ~ "Sympatry: niche overlap",
        range_zone == 3 &  in_bee_niche & !in_plant_niche ~ "Sympatry: bee niche only",
        range_zone == 3 & !in_bee_niche &  in_plant_niche ~ "Sympatry: plant niche only",
        range_zone == 3 & !in_bee_niche & !in_plant_niche ~ "Sympatry: neither niche",
        range_zone == 1 &  in_bee_niche                   ~ "Bee range: in niche",
        range_zone == 1 & !in_bee_niche                   ~ "Bee range: outside niche",
        range_zone == 2 &  in_plant_niche                 ~ "Plant range: in niche",
        range_zone == 2 & !in_plant_niche                 ~ "Plant range: outside niche",
        TRUE ~ NA_character_
      )
    )
  
  # Create CI for number of cells within zone 3 (shared overlap)
  n_boots     <- ncol(bee_boot_mat)
  boot_counts <- sapply(seq_len(n_boots), function(i) {
    sum(env_df$range_zone == 3 &
          bee_boot_mat[, i] &
          plant_boot_mat[, i], na.rm = TRUE)
  })
  
  sympatry_ci <- quantile(boot_counts, probs = c(0.025, 0.25, 0.50, 0.75, 0.975))
  
  sympatry_summary <- tibble(
    year             = target_year,
    median_doy       = target_doy,
    boot_median      = sympatry_ci["50%"],
    boot_ci_lower_95 = sympatry_ci["2.5%"],
    boot_ci_upper_95 = sympatry_ci["97.5%"],
    boot_ci_lower_50 = sympatry_ci["25%"],
    boot_ci_upper_50 = sympatry_ci["75%"]
  )
  
  message(sprintf("  Bootstrap median sympatry cells: %d (95%% CI: %d - %d)",
                  round(sympatry_ci["50%"]),
                  round(sympatry_ci["2.5%"]),
                  round(sympatry_ci["97.5%"])))
  
  return(list(
    year             = target_year,
    doy              = target_doy,
    env_df           = env_df,
    sympatry_summary = sympatry_summary
  ))
}

# Grab Year - Median Phenometric estimates, and run 
median_est <- readRDS("./outputs/rds-objects/a_holo_range_phenometric_median_estimates.rds")

results_list <- lapply(seq_len(nrow(median_est)), function(i) {
  project_year(
    target_year         = median_est$year[i],
    target_doy          = round(median_est$median_doy[i]),
    hv_bee              = hv_bee,
    hv_plant            = hv_plant,
    hv_boots_bee        = hv_boots_bee,
    hv_boots_plant      = hv_boots_plant,
    range_identity      = range_identity,
    union_mask          = union_mask,
    sympatry_mask       = sympatry_mask,
    cfvo_moll           = cfvo_moll,
    sand_moll           = sand_moll,
    silt_moll           = silt_moll,
    clay_moll           = clay_moll,
    wtd_moll            = wtd_moll,
    pooled_scale_params = pooled_scale_params,
    tmean_pheno_pca     = tmean_pheno_pca,
    env_vars            = env_vars,
    n_pcs               = n_pcs,
    a_holo_dist         = a_holo_dist,
    ref_10km            = ref_10km,
    n_cores             = 10
  )
})
names(results_list) <- paste0("yr_", median_est$year)

saveRDS(results_list,
        "./outputs/rds-objects/psoro-emo-yearly-projection-results.rds")

# create sympatry tble
sympatry_table <- bind_rows(lapply(results_list, function(r) r$sympatry_summary))
print(sympatry_table)
saveRDS(sympatry_table,
        "./outputs/rds-objects/psoro-emo-sympatry-cell-counts.rds")

# Rebuild the rasters from the env data
class_colors <- c(
  "0" = "grey92", "1" = "#a8d5a2", "2" = "grey80", "3" = "#7bb8d4",
  "4" = "#d9d9d9", "5" = "#2d8a4e", "6" = "#1a6b99", "7" = "goldenrod"
)
class_labels <- c(
  "0" = "Plant range: outside niche", "1" = "Plant range: in niche",
  "2" = "Bee range: outside niche", "3" = "Bee range: in niche",
  "4" = "Sympatry: neither niche", "5" = "Sympatry: plant niche only",
  "6" = "Sympatry: bee niche only", "7" = "Sympatry: niche overlap"
)
rebuild_rasts <- function(result, ref_rast) {
  class_rast <- rast(
    result$env_df %>%
      mutate(class_num = case_when(
        geo_niche_class == "Sympatry: niche overlap" ~ 7,
        geo_niche_class == "Sympatry: bee niche only" ~ 6,
        geo_niche_class == "Sympatry: plant niche only" ~ 5,
        geo_niche_class == "Sympatry: neither niche" ~ 4,
        geo_niche_class == "Bee range: in niche" ~ 3,
        geo_niche_class == "Bee range: outside niche" ~ 2,
        geo_niche_class == "Plant range: in niche" ~ 1,
        geo_niche_class == "Plant range: outside niche" ~ 0,
        TRUE ~ NA_real_
      )) %>%
      select(x, y, class_num),
    type = "xyz", crs = crs(ref_rast)
  )
  
  conf_rast <- rast(
    result$env_df %>% select(x, y, prop_boot_overlap),
    type = "xyz", crs = crs(ref_rast)
  )
  
  list(class_rast = class_rast, conf_rast = conf_rast)
}
results_for_maps <- lapply(results_list, function(result) {
  rasts <- rebuild_rasts(result, a_holo_dist)
  result$class_rast <- rasts$class_rast
  result$conf_rast <- rasts$conf_rast
  result
})
# Create a map per year so I can check things...
# Only sympatry/overlap classes needed
class_colors <- c(
  "4" = "#d9d9d9",
  "5" = "#2d8a4e",
  "6" = "#1a6b99",
  "7" = "goldenrod"
)
class_labels <- c(
  "4" = "Overlap: neither niche",
  "5" = "Overlap: plant niche only",
  "6" = "Overlap: bee niche only",
  "7" = "Overlap: both niches"
)

make_year_maps <- function(result, polys) {
  yr  <- result$year
  doy <- result$doy
  
  # Filter env_df to sympatry zone only
  env_df_sym <- result$env_df %>%
    filter(range_zone == 3)
  
  # Rebuild class raster from sympatry-only rows
  class_rast_sym <- rast(
    env_df_sym %>%
      mutate(class_num = case_when(
        geo_niche_class == "Sympatry: niche overlap"    ~ 7,
        geo_niche_class == "Sympatry: bee niche only"   ~ 6,
        geo_niche_class == "Sympatry: plant niche only" ~ 5,
        geo_niche_class == "Sympatry: neither niche"    ~ 4,
        TRUE ~ NA_real_
      )) %>%
      select(x, y, class_num),
    type = "xyz", crs = crs(result$class_rast)
  )
  
  # Confidence raster — sympatry only, all overlap classes
  conf_rast_sym <- rast(
    env_df_sym %>%
      select(x, y, prop_boot_overlap),
    type = "xyz", crs = crs(result$conf_rast)
  )
  
  # Strict overlap mask (both niches) for confidence map
  overlap_mask <- rast(
    env_df_sym %>%
      transmute(x, y,
                overlap_mask = if_else(
                  geo_niche_class == "Sympatry: niche overlap", 1, NA_real_
                )),
    type = "xyz", crs = crs(result$conf_rast)
  )
  
  rast_ext <- ext(class_rast_sym)
  
  map_class <- ggplot() +
    geom_sf(data = polys, fill = "white", color = "grey60", linewidth = 0.2) +
    geom_spatraster(data = as.factor(class_rast_sym)) +
    scale_fill_manual(
      values   = class_colors,
      labels   = class_labels,
      na.value = "transparent",
      name     = NULL
    ) +
    coord_sf(xlim    = c(rast_ext$xmin, rast_ext$xmax),
             ylim    = c(rast_ext$ymin, rast_ext$ymax),
             expand  = FALSE) +
    labs(title    = sprintf("Phenological Niche \u00d7 Geographic Overlap"),
         subtitle = "A. hololeuca \u00d7 P. emoryi",
         x = NULL, y = NULL) +
    theme_classic() +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = 7)) +
    guides(fill = guide_legend(ncol = 2))
  
  map_conf <- ggplot() +
    geom_sf(data = polys, fill = "white", color = "grey60", linewidth = 0.2) +
    geom_spatraster(data = mask(conf_rast_sym, overlap_mask)) +
    scale_fill_gradientn(
      colors   = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      values   = scales::rescale(c(0, 0.25, 0.50, 0.75, 1.0)),
      na.value = "transparent",
      name     = "Bootstrap\nProportion",
      limits   = c(0, 1)
    ) +
    coord_sf(xlim    = c(rast_ext$xmin, rast_ext$xmax),
             ylim    = c(rast_ext$ymin, rast_ext$ymax),
             expand  = FALSE) +
    labs(title    = sprintf("Overlap Confidence \u2014 %d (DOY %d)", yr, doy),
         subtitle = "Proportion of bootstraps supporting niche overlap",
         x = NULL, y = NULL) +
    theme_classic() +
    theme(legend.position = "right")
  
  map_class + map_conf
}

# Save each year individually
for (result in results_for_maps) {
  p <- make_year_maps(result, polys)
  ggsave(
    sprintf("./outputs/figures/psoro-emo-year-%d-niche-projections.png",
            result$year),
    plot      = p,
    width     = 12.5,
    height    = 12.5,
    dpi       = 600,
    limitsize = FALSE
  )
  message(sprintf("  Saved map for year %d", result$year))
}

# Sympatry overlap cell plot
sympatry_plot <- ggplot(sympatry_table,
                        aes(x = factor(year), y = boot_median)) +
  geom_errorbar(aes(ymin = boot_ci_lower_95, ymax = boot_ci_upper_95),
                width = 0.2, color = "grey60", linewidth = 0.6) +
  geom_errorbar(aes(ymin = boot_ci_lower_50, ymax = boot_ci_upper_50),
                width = 0, color = "grey30", linewidth = 1.2) +
  geom_point(shape = 21, fill = "steelblue", color = "grey30", size = 4) +
  geom_text(aes(label = paste0("DOY ", median_doy), y = boot_ci_upper_95),
            vjust = -0.8, size = 3, color = "grey40") +
  scale_y_continuous(labels = scales::comma) +
  labs(
    x        = "Year",
    y        = "Sympatric Niche Overlap Cells",
    title    = "Annual Realized Phenological Niche Overlap \u2014 A. hololeuca \u00d7 P. emoryi",
    subtitle = "Point = bootstrap median | Bars = 50% and 95% bootstrap intervals"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10))

# save...
ggsave(
  "./outputs/figures/psoro-emo-sympatry-cell-counts.png",
  plot   = sympatry_plot,
  width  = 12,
  height = 7,
  dpi    = 600
)
