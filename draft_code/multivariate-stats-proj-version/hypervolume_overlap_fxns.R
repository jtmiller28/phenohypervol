## Function to run spatial temporal thinning 
spat_temp_thin <- function(df, edaphic_stack){
  ## Spatial Thinning
  # reduce redundancy for hypervolume calc by not allowing over representation per cell per year
  # make 2 week bins, only allow unique 2 week bins to occur per year per pixel
  # Create a SpatVector from your WGS84 coordinates
  occ_vect <- vect(df, 
                   geom = c("longitude", "latitude"), 
                   crs = "EPSG:4326")
  # Reproject to match Mollweide raster
  occ_vect_moll <- project(occ_vect, crs(edaphic_stack[[1]]))
  
  # Extract cell IDs
  df$cell_id <- cellFromXY(
    edaphic_stack[[1]], 
    crds(occ_vect_moll)
  )
  df_thinned <- df |> 
    mutate(biweekly_bin = ceiling(dayOfYear / 14)) |> 
    group_by(cell_id, year, biweekly_bin) |> 
    slice_sample(n = 1) |> 
    ungroup()
  message(nrow(df_thinned), " Observations Remaining After Spatial and Temporal Thinning")
  return(df_thinned)
}

### Function for testing niche differentiation from a null pool of both species (Chen et al. 2024)
test_niche_diff <- function(hv_bee, hv_plant, 
                            climate_bee, climate_plant, 
                            n_boot, n_cores){
  

  # Combine occs to create a null 'full' hypervolume
  combined_sample <- rbind(climate_bee, climate_plant)
  population_hat <- hypervolume(combined_sample, name = "combined")
  
  # declare names for clarity in paths
  bee_name <- hv_bee@Name
  plant_name <- hv_plant@Name
  bee_point_count <- nrow(climate_bee)
  plant_point_count <- nrow(climate_plant)
  
  # Remove previous runs if applicable
  unlink(file.path("./Objects", paste0(gsub(" ", "_", tolower(bee_name)), "_x_", gsub(" ", "_", tolower(plant_name)), "_bs_", bee_point_count)), recursive = TRUE)
  unlink(file.path("./Objects", paste0(gsub(" ", "_", tolower(bee_name)), "_x_", gsub(" ", "_", tolower(plant_name)), "_bs_", plant_point_count)), recursive = TRUE)
  
  # Bootstrap at each sample size separately
  path_size_bee <- hypervolume_resample(
    paste0(gsub(" ", "_", tolower(bee_name)), "_x_", gsub(" ", "_", tolower(plant_name)), "_bs_", bee_point_count), # path name under ./Objects/
    population_hat, # give full combined hypervolume, this is the null hyp
    method = "bootstrap",
    n = n_boot, # number of resamplings, 100 for now, will up to 1000 for final
    points_per_resample = nrow(climate_bee), # resample at number of bee obs
    cores = n_cores # num of cores to supply
  )
  path_size_plant <- hypervolume_resample(
    paste0(gsub(" ", "_", tolower(bee_name)), "_x_", gsub(" ", "_", tolower(plant_name)), "_bs_", plant_point_count),
    population_hat, # give full combined hypervolume, this is the null hyp
    method = "bootstrap",
    n = n_boot, # number of resamplings, 100 for now, will up to 1000 for final
    points_per_resample = nrow(climate_plant), # resample at number of bee obs
    cores = n_cores # num of cores to supply
  )
  
  # Run overlap test
  result <- hypervolume_overlap_test(
    hv_bee,
    hv_plant,
    c(path_size_bee, path_size_plant),
    cores = n_cores
  )
  
  return(result)
  
}

eval_overlap_w_CIs <- function(hv_bee, hv_plant, climate_bee, climate_plant, n_boot, n_cores){
  
  # declare names for clarity in paths
  bee_name <- hv_bee@Name
  plant_name <- hv_plant@Name

  # check the overlap stats for the initial hypervolumes
  hv_set <- hypervolume_set(hv_bee, hv_plant, check.memory = FALSE)
  hv_overlap_obs_stat <- hypervolume_overlap_statistics(hv_set)
  # record observed amounts 
  sorensen_obs <- hv_overlap_obs_stat[2]
  bee_unique_frac_obs <- hv_overlap_obs_stat[3]
  plant_unique_frac_obs <- hv_overlap_obs_stat[4]
  
  ## Bootstrap single sp hypervolumes & compare overlap to make CIs
  bs_name_bee <- paste0(gsub(" ", "_", tolower(bee_name)), "_for_", gsub(" ", "_", tolower(plant_name)), "_comp", "_bs")
  bs_name_plant <- paste0(gsub(" ", "_", tolower(plant_name)), "_for_", gsub(" ", "_", tolower(bee_name)), "_comp", "_bs")
  unlink(file.path("./Objects", bs_name_bee), recursive = TRUE)
  unlink(file.path("./Objects", bs_name_plant), recursive = TRUE)
  
  path_bee <- hypervolume_resample(
      bs_name_bee, # path out
      hv_bee, # hypervolume to bootstrap
      method = "bootstrap",
      n = n_boot, # number of bootstraps
      points_per_resample = "sample_size",
      cores = n_cores # number of cores we assign
    )
  message("Finished Bee phenohypervolume bootstraps...")
  
  path_plant <- hypervolume_resample(
      bs_name_plant,
      hv_plant,
      method = "bootstrap",
      n = n_boot,
      points_per_resample = "sample_size",
      cores = n_cores
    )
  message("Finished Plant phenohypervolume bootstraps...")
  
  # create an overlap confidence interval   
  overlap_confidence <- hypervolume_overlap_confidence(
    path_bee,
    path_plant,
    cores = n_cores
  )
  # record the relevant stats 
  sorensen_ci <- overlap_confidence$sorensen
  bee_unique_frac_ci <- overlap_confidence$frac_unique_1
  plant_unique_frac_ci <- overlap_confidence$frac_unique_2
  
  # Set up cluster for remaining parallel steps 
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE) # kill once done
  parallel::clusterEvalQ(cl, library(hypervolume))
  
  ## Calculate volumes for each (not really sure how useful these are but for fun)
  # observed hypervolume volumes
  obs_bee_vol <- get_volume(hv_bee)
  obs_plant_vol <- get_volume(hv_plant)
  
  # CIs of these hypervolumes using the bootstraps...
  # function to compute volume CI from bootstrap path
  get_volume_ci <- function(path, cl, probs = c(0.025, 0.975)) {
    # list out bs files
    files <- list.files(path, pattern = "\\.rds$", full.names = TRUE)
    # compute volume of each bs
    volumes <- unlist(parallel::parLapply(cl, files, function(f) {
      hv <- readRDS(f)
      get_volume(hv)
    }))
    # return quantile based CI
    quantile(volumes, probs = probs)
  }
  # run this on the bootstrap paths for bee and plant
  bee_total_volume_ci <- get_volume_ci(path_bee, cl)
  plant_total_volume_ci <- get_volume_ci(path_plant, cl)
  ## Measure the intersection volume
  # observed intersection volume
  observed_intersection_volume <- get_volume(hv_set@HVList$Intersection)
  # also get the intersection volume across all bee x plant bootstrap pairs
  get_intersection_volume_ci <- function(path_bee, path_plant, cl,
                                         probs = c(0.025, 0.975),
                                         check.memory = FALSE) {
    bee_files   <- list.files(path_bee,   pattern = "\\.rds$", full.names = TRUE)
    plant_files <- list.files(path_plant, pattern = "\\.rds$", full.names = TRUE)
    
    # Build all bee x plant file pairs
    pairs <- expand.grid(bee_file = bee_files, plant_file = plant_files,
                         stringsAsFactors = FALSE)
    
    parallel::clusterExport(cl, varlist = "check.memory", envir = environment())
    
    intersection_volumes <- unlist(parallel::parLapply(cl, seq_len(nrow(pairs)), function(i) {
      hv_bee_bs   <- readRDS(pairs$bee_file[i])
      hv_plant_bs <- readRDS(pairs$plant_file[i])
      hv_pair_set <- hypervolume_set(hv_bee_bs, hv_plant_bs, check.memory = check.memory)
      get_volume(hv_pair_set@HVList$Intersection)
    }))
    
    list(
      estimate = observed_intersection_volume,
      ci = quantile(intersection_volumes, probs = probs, na.rm = TRUE),
      bootstrap_distribution = intersection_volumes
    )
  }
  # run to get result...
  intersection_volume_result <- get_intersection_volume_ci(
    path_bee   = path_bee,
    path_plant = path_plant,
    cl         = cl
  )
  ## Get Centroid dist CI from each plant x bee combo 
  # get an observed estimate from just the regular hypervolumes
  observed_centroid_distance <- hypervolume_distance(
    hv_bee,
    hv_plant,
    type = "centroid"
  )
  
  # Bootstrap CI from every bee × plant bootstrap combination
  get_centroid_distance_ci <- function(path_bee, path_plant, cl,
                                       observed_centroid_distance,
                                       probs = c(0.025, 0.975)) {
    bee_files   <- list.files(path_bee,   pattern = "\\.rds$", full.names = TRUE)
    plant_files <- list.files(path_plant, pattern = "\\.rds$", full.names = TRUE)
    
    pairs <- expand.grid(bee_file = bee_files, plant_file = plant_files,
                         stringsAsFactors = FALSE)
    
    centroid_distances <- unlist(parallel::parLapply(cl, seq_len(nrow(pairs)), function(i) {
      hv_bee_bs   <- readRDS(pairs$bee_file[i])
      hv_plant_bs <- readRDS(pairs$plant_file[i])
      hypervolume_distance(hv_bee_bs, hv_plant_bs, type = "centroid")
    }))
    
    list(
      estimate = observed_centroid_distance,
      ci = quantile(centroid_distances, probs = probs, na.rm = TRUE),
      bootstrap_distribution = centroid_distances
    )
  }
  
  centroid_distance_result <- get_centroid_distance_ci(
    path_bee                  = path_bee,
    path_plant                = path_plant,
    cl                        = cl,
    observed_centroid_distance = observed_centroid_distance
  )
  
 
  return(list(
    sorensen_obs = sorensen_obs, 
    sorensen_ci = sorensen_ci,
    bee_unique_frac_obs = bee_unique_frac_obs, 
    bee_unique_frac_ci = bee_unique_frac_ci, 
    plant_unique_frac_obs = plant_unique_frac_obs,
    plant_unique_frac_ci = plant_unique_frac_ci,
    bee_total_volume_obs = obs_bee_vol, 
    bee_total_volume_ci = bee_total_volume_ci,
    plant_total_volume_obs = obs_plant_vol, 
    plant_total_volume_ci = plant_total_volume_ci, 
    intersection_volume_obs = observed_intersection_volume,
    intersection_volume_ci = intersection_volume_result$ci, 
    centroid_distance_obs = centroid_distance_result$estimate,
    centroid_distance_ci = centroid_distance_result$ci
  ))
  
}

retrieve_random_points_from_bootstraps <- function(hv_focal, hv_compare){
  name <- paste0(gsub(" ", "_", tolower(hv_focal@Name)), "_for_", gsub(" ", "_", tolower(hv_compare@Name)), "_comp", "_bs")
  # Load bootstrap random points for taxon
  boot_files <- list.files(paste0("./Objects/", name), 
                           pattern = "\\.rds$", full.names = TRUE)
  
  boot_points <- lapply(boot_files, function(f) {
    hv <- readRDS(f)
    as.data.frame(hv@RandomPoints) |>
      mutate(boot_id = f, species = name)
  })
    
  boot_points_df <- bind_rows(boot_points)
  
  return(boot_points_df)
}


retrieve_random_points_from_bootstraps <- function(hv_focal, hv_compare) {
  name <- paste0(gsub(" ", "_", tolower(hv_focal@Name)), "_for_",
                 gsub(" ", "_", tolower(hv_compare@Name)), "_comp", "_bs")
  boot_files <- list.files(paste0("./Objects/", name),
                           pattern = "\\.rds$", full.names = TRUE)
  boot_points <- lapply(boot_files, function(f) {
    hv <- readRDS(f)
    as.data.frame(hv@RandomPoints) |>
      mutate(boot_id = f)
  })
  bind_rows(boot_points)
}



### Version of plot pca where we return 2 plots, one with all vars and one with only signif vars
plot_pca_overlap <- function(hv_bee, hv_plant,
                             pca_in, species_labels, label_lookup,
                             sig_pc_idx,
                             sig_loadings_per_pc,
                             kde_smooth = 1, confidence_vals = c(0.75),
                             niche_diff_result, overlap_result) {
  
  bee_name   <- hv_bee@Name
  plant_name <- hv_plant@Name
  
  boot_points_bee_df   <- retrieve_random_points_from_bootstraps(hv_focal = hv_bee,   hv_compare = hv_plant)
  boot_points_plant_df <- retrieve_random_points_from_bootstraps(hv_focal = hv_plant, hv_compare = hv_bee)
  
  all_boot_points <- bind_rows(
    boot_points_bee_df   |> dplyr::mutate(species = bee_name),
    boot_points_plant_df |> dplyr::mutate(species = plant_name)
  )
  all_boot_points$species <- factor(all_boot_points$species, levels = c(bee_name, plant_name))
  
  n_pcs <- length(sig_pc_idx)
  colnames(all_boot_points)[1:n_pcs] <- paste0("Comp.", sig_pc_idx)
  
  species_colors    <- setNames(c("#D55E00", "#1B7837"), c(bee_name, plant_name))
  confidence_levels <- confidence_vals
  
  scores_df <- as.data.frame(pca_in$scores)
  scores_df$species <- species_labels
  
  eig      <- pca_in$sdev^2
  prop_var <- eig / sum(eig)
  pc_labels <- setNames(
    sprintf("PC%d (%.1f%%)", sig_pc_idx, prop_var[sig_pc_idx] * 100),
    paste0("Comp.", sig_pc_idx)
  )
  
  ## Helper: filter_loadings = TRUE restricts to sig vars; FALSE keeps all
  make_loadings_df <- function(pc_x, pc_y, filter_loadings) {
    cx_name <- paste0("Comp.", pc_x)
    cy_name <- paste0("Comp.", pc_y)
    
    if (filter_loadings) {
      sig_vars <- union(sig_loadings_per_pc[[cx_name]], sig_loadings_per_pc[[cy_name]])
    } else {
      sig_vars <- seq_len(nrow(pca_in$loadings))  # all variables
    }
    
    df <- as.data.frame(pca_in$loadings[sig_vars, c(pc_x, pc_y), drop = FALSE])
    colnames(df) <- c("PCx", "PCy")
    df$feature <- dplyr::recode(rownames(df), !!!label_lookup)
    
    scale_factor <- max(abs(scores_df[, c(pc_x, pc_y)])) * 0.8
    df$PCx <- df$PCx * scale_factor
    df$PCy <- df$PCy * scale_factor
    df
  }
  
  ## Sorensen annotation
  sig_stars <- function(p) {
    if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
  }
  
  p_val     <- niche_diff_result$p_values$sorensen
  p_display <- ifelse(p_val == 0, "< 0.001", paste0("= ", round(p_val, 3)))
  ci_band   <- overlap_result$sorensen_ci
  sorensen_label <- paste0(
    "Sørensen Similarity\n",
    "Observed: ", round(overlap_result$sorensen_obs, 3), "\n",
    "95% CI: [", round(ci_band[[1]], 3), ", ", round(ci_band[[2]], 3), "]\n",
    "p ", p_display, sig_stars(p_val)
  )
  
  legend_title         <- paste0("Smoothed Envelopes \n at ",
                                 paste0(confidence_levels * 100, "%", collapse = " & "),
                                 " Bootstrap \n Resampling")
  legend_title_pattern <- "Confidence Envelope"
  
  library(ggpattern)
  
  build_pc_plot <- function(pc_x, pc_y, filter_loadings, annotate_sorensen = FALSE) {
    cx <- paste0("Comp.", pc_x)
    cy <- paste0("Comp.", pc_y)
    loadings_df <- make_loadings_df(pc_x, pc_y, filter_loadings)
    
    sorted_levels <- sort(confidence_levels)
    n_levels      <- length(sorted_levels)
    
    pattern_map <- setNames(
      ifelse(seq_along(sorted_levels) == n_levels, "circle", "none"),
      as.character(sorted_levels)
    )
    pattern_labels <- setNames(
      paste0(sorted_levels * 100, "% envelope"),
      as.character(sorted_levels)
    )
    
    p <- ggplot() +
      stat_density_2d(
        data        = all_boot_points,
        aes(
          x       = .data[[cx]],
          y       = .data[[cy]],
          fill    = species,
          pattern = after_stat(as.character(round(level, 6)))
        ),
        geom             = "polygon_pattern",
        contour_var      = "ndensity",
        breaks           = sorted_levels,
        h                = c(kde_smooth, kde_smooth),
        alpha            = 0.3,
        color            = NA,
        pattern_density  = 0.12,
        pattern_spacing  = 0.025,
        pattern_angle    = 45,
        pattern_colour   = "black",
        pattern_alpha    = 0.7
      ) +
      scale_fill_manual(values = species_colors, name = legend_title) +
      scale_color_manual(values = species_colors, name = legend_title, guide = "none") +
      scale_pattern_manual(values = pattern_map, labels = pattern_labels,
                           name = legend_title_pattern) +
      guides(
        fill    = guide_legend(order = 1),
        pattern = guide_legend(order = 2,
                               override.aes = list(fill = "grey", alpha = 0.6, color = NA))
      ) +
      stat_density_2d(
        data        = all_boot_points,
        aes(x = .data[[cx]], y = .data[[cy]], color = species),
        geom        = "density_2d",
        contour_var = "ndensity",
        breaks      = sorted_levels,
        h           = c(kde_smooth, kde_smooth),
        linewidth   = 0.6,
        alpha       = 1.0
      ) +
      geom_segment(
        data = loadings_df,
        aes(x = 0, y = 0, xend = PCx, yend = PCy),
        arrow     = arrow(length = unit(0.3, "cm"), type = "closed"),
        color     = "grey10",
        linewidth = 0.6,
        lineend   = "round"
      ) +
      geom_text_repel(
        data             = loadings_df,
        aes(x = PCx, y = PCy, label = feature),
        color            = "grey10",
        size             = 2.5,
        fontface         = "bold",
        box.padding      = 0.8,
        point.padding    = 0.4,
        force            = 3,
        force_pull       = 0.5,
        max.overlaps     = Inf,
        segment.color    = "grey20",
        segment.size     = 0.4,
        segment.linetype = "dashed",
        bg.color         = "white",
        bg.r             = 0.15
      ) +
      labs(
        x     = pc_labels[[cx]],
        y     = pc_labels[[cy]],
        title = paste0(bee_name, " Phenological Niche Overlap with ", plant_name)
      ) +
      theme_bw() +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "darkgrey"),
        legend.position  = "right",
        legend.key.size  = unit(0.8, "lines"),
        legend.text      = element_text(size = 8, face = "italic"),
        axis.title       = element_text(size = 10),
        plot.title       = element_text(size = 10, face = "bold")
      ) +
      coord_equal()
    
    if (annotate_sorensen) {
      # p <- p + annotate(
      #   "label",
      #   x = Inf, y = Inf,
      #   label      = sorensen_label,
      #   hjust      = 1.05, vjust = 1.05,
      #   size       = 3.2,
      #   color      = "grey10",
      #   fill       = "white",
      #   label.size = 0.5,
      #   fontface   = "bold",
      #   family     = "sans"
      # )
    }
    p
  }
  
  pc_pairs  <- combn(sig_pc_idx, 2, simplify = FALSE)
  pair_names <- sapply(pc_pairs, function(pair) paste0("PC", pair[1], "_PC", pair[2]))
  
  ## Build both sets
  plots_all <- lapply(seq_along(pc_pairs), function(i) {
    pair <- pc_pairs[[i]]
    build_pc_plot(pc_x = pair[1], pc_y = pair[2],
                  filter_loadings = FALSE, annotate_sorensen = (i == 1))
  })
  
  plots_sig <- lapply(seq_along(pc_pairs), function(i) {
    pair <- pc_pairs[[i]]
    build_pc_plot(pc_x = pair[1], pc_y = pair[2],
                  filter_loadings = TRUE, annotate_sorensen = (i == 1))
  })
  
  names(plots_all) <- pair_names
  names(plots_sig) <- pair_names
  
  list(
    all_vars  = plots_all,
    sig_vars_only = plots_sig
  )
}
