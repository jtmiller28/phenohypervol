### Title: 001 Hypervolume A. hololeuca x P. emoryi
### Author: JT Miller

## Purpose: Construct Hypervolumes for a bee-plant pair and take metrics/statistics 

# Load libraries
library(hypervolume)
library(ggplot2)
library(terra)
library(data.table)
library(tidyverse)
library(foreach)
library(doParallel)
library(ggtext)
library(ggrepel)
library(patchwork)
library(PCAtest)
library(ggpattern)

# source hypervolume overlap functions, contains the bulk of code I used to construct the hypervolume tests and some
# long plotting...
source("./draft_code/multivariate-stats-proj-version/hypervolume_overlap_fxns.R")
# Read in data w/env (this is done prior in another script, but since it takes a 
# long time to run, I'll just consider this my 'data collection' for class...)
bee_data_w_env <- readRDS("./outputs/rds-objects/a_holo_data_w_env.rds")
psoro_data_w_env <- readRDS("./outputs/rds-objects/Psorothamnus_emoryi_w_env.rds")

# Presumably, edaphic variables will be constant, while climatic variables will need to be flexible. Here, I will load in all edaphic layers at 1km 
edaphic <- list.files("./data/vars_30s_deserts_moll/", full.names = TRUE)
# We will use Clay, Sand, Silt, Coarse Fragments, and Ground Water as 'static layers' 
edaphic <- edaphic[grep("clay.tif|gwfan.tif|cfvo.tif|sand.tif|silt.tif", edaphic)] 
edaphic_stack <- terra::rast(edaphic)

# Thin spatially and temporally
bee_data_thinned <- spat_temp_thin(bee_data_w_env, edaphic_stack = edaphic_stack)
psoro_data_thinned <- spat_temp_thin(psoro_data_w_env, edaphic_stack = edaphic_stack)

# Combine datasets for PCA 
bee_data_less <- bee_data_thinned |> select(-eventDate)
psoro_data_less <- psoro_data_thinned |> select(-verbatimScientificName)

bee_and_psoro_df <- rbind(bee_data_less,psoro_data_less)

# Remove Fall occurrences 
bee_and_psoro_df <- bee_and_psoro_df |> 
  filter(month %in% c(1:7))

# Visualize transformations that will need to occur: 
sample_data <- bee_and_psoro_df |> select(sand, cfvo, WTD, cum_prcp_7d, cum_prcp_30d, 
                                          cum_prcp_90d, cum_prcp_180d, mean_tmin_7d, mean_tmin_30d, 
                                          mean_tmin_90d, mean_tmin_180d, mean_tmean_7d, mean_tmean_30d, 
                                          mean_tmean_90d, mean_tmean_180d, mean_tmax_7d, mean_tmax_30d, 
                                          mean_tmax_90d, mean_tmax_180d)
sample_long <- pivot_longer(sample_data, everything(), names_to = "Variable", values_to = "Value")
ggplot(sample_long, aes(x = Value)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black") +
  facet_wrap(~Variable, scales = "free") +
  theme_minimal() + 
  ggtitle("Prior to Transforming") 

# Transform
bee_and_psoro_df <- bee_and_psoro_df |> 
  mutate(cum_prcp_7d_sqrt = sqrt(cum_prcp_7d), 
         cum_prcp_30d_sqrt = sqrt(cum_prcp_30d), 
         cum_prcp_90d_sqrt = sqrt(cum_prcp_90d), 
         cum_prcp_180d_sqrt = sqrt(cum_prcp_180d),
         mean_tmin_7d_log = log1p(mean_tmin_7d), 
         mean_tmin_30d_log = log1p(mean_tmin_30d), 
         mean_tmin_90d_log = log1p(mean_tmin_90d),
         mean_tmean_30d_log = log1p(mean_tmean_30d), 
         mean_tmean_90d_log = log1p(mean_tmean_90d),
         mean_tmax_30d_log = log1p(mean_tmax_30d), 
         mean_tmax_90d_log = log1p(mean_tmax_90d), 
         WTD_abs_sqrt = sqrt(abs(WTD)))

# remove any nas
bee_and_psoro_df <- bee_and_psoro_df |> 
  filter(!is.na(cum_prcp_7d_sqrt) & !is.na(cum_prcp_30d_sqrt) & 
           !is.na(cum_prcp_90d_sqrt) & !is.na(cum_prcp_180d_sqrt) &
           !is.na(mean_tmin_7d_log) & 
           !is.na(mean_tmin_30d_log) & !is.na(mean_tmin_90d_log) &
           !is.na(mean_tmean_30d_log) & !is.na(mean_tmean_90d_log) &
           !is.na(mean_tmax_90d_log) & !is.na(WTD_abs_sqrt))

# try transformed
sample_data <- bee_and_psoro_df |> select(sand, cfvo, WTD_abs_sqrt, cum_prcp_7d_sqrt, cum_prcp_30d_sqrt, 
                                          cum_prcp_90d_sqrt, cum_prcp_180d_sqrt, mean_tmin_7d_log, mean_tmin_30d_log, 
                                          mean_tmin_90d_log, mean_tmean_7d, mean_tmean_30d_log, 
                                          mean_tmean_90d_log, mean_tmax_7d, mean_tmax_30d, 
                                          mean_tmax_90d_log)
sample_long <- pivot_longer(sample_data, everything(), names_to = "Variable", values_to = "Value")
ggplot(sample_long, aes(x = Value)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black") +
  facet_wrap(~Variable, scales = "free") +
  theme_minimal() + 
  ggtitle("Post to Transforming") # transform precip and WTD vars

# Throw out precip prior to 90d, too skewed to transform 

bee_and_psoro_df <- bee_and_psoro_df |> select(-cum_prcp_7d_sqrt, -cum_prcp_30d_sqrt)

# Store species labels as a separate vector before selecting numeric columns
species_labels <- bee_and_psoro_df$species

# simplify 
bee_and_psoro_df <- bee_and_psoro_df |> select(mean_tmin_7d_log, mean_tmin_30d_log, mean_tmin_90d_log, 
                                               mean_tmax_7d, mean_tmax_30d, mean_tmax_90d_log, mean_tmean_7d, 
                                               mean_tmean_30d_log, mean_tmean_90d_log, cum_prcp_90d_sqrt, cum_prcp_180d_sqrt, WTD_abs_sqrt, sand, clay, cfvo, silt)

# Split temp into 3 categories 
bee_and_psoro_tmin <- bee_and_psoro_df |> select(mean_tmin_7d_log, mean_tmin_30d_log, mean_tmin_90d_log, 
                                                 cum_prcp_90d_sqrt, cum_prcp_180d_sqrt, WTD_abs_sqrt, sand, clay, cfvo, silt)
bee_and_psoro_tmean <- bee_and_psoro_df |> select(mean_tmean_7d, mean_tmean_30d_log, mean_tmean_90d_log, 
                                                  cum_prcp_90d_sqrt, cum_prcp_180d_sqrt, WTD_abs_sqrt, sand, clay, cfvo, silt)
bee_and_psoro_tmax <- bee_and_psoro_df |> select(mean_tmax_7d, mean_tmax_30d, mean_tmax_90d_log,  
                                                 cum_prcp_90d_sqrt, cum_prcp_180d_sqrt, WTD_abs_sqrt, sand, clay, cfvo, silt)

# apply a z-score transformation
Zbee_and_psoro_tmin <-as.data.frame(scale(bee_and_psoro_tmin))
Zbee_and_psoro_tmean <-as.data.frame(scale(bee_and_psoro_tmean))
Zbee_and_psoro_tmax <-as.data.frame(scale(bee_and_psoro_tmax))


# Save the pooled & scaled params to be used later in geographic projections 
Zbee_and_psoro_tmean_mat <- scale(bee_and_psoro_tmean) # same thing, just allows pulling out the scale & center 
pooled_scale_params <- list(
  center = attr(Zbee_and_psoro_tmean_mat, "scaled:center"),
  scale  = attr(Zbee_and_psoro_tmean_mat, "scaled:scale")
)
saveRDS(pooled_scale_params, "./outputs/rds-objects/a_holo_x_psoro_emo_pooled_scaled_params.rds")
# Run PCA
tmin_pheno_pca <- princomp(Zbee_and_psoro_tmin, cor = FALSE)
tmean_pheno_pca <- princomp(Zbee_and_psoro_tmean, cor = FALSE)
tmax_pheno_pca <- princomp(Zbee_and_psoro_tmax, cor = FALSE)

plot(tmin_pheno_pca, type="lines") # can try to visualize to find the elbow
plot(tmean_pheno_pca, type="lines")
plot(tmax_pheno_pca, type="lines")
summary(tmin_pheno_pca)
summary(tmean_pheno_pca)
summary(tmax_pheno_pca)

loadings(tmin_pheno_pca)
loadings(tmean_pheno_pca)
loadings(tmax_pheno_pca)

## Use a permutation test to check whether vars loading are signif
set.seed(27)
perm_results<-PCA_bee_psoro_tmean_result<-PCAtest(Zbee_and_psoro_tmean, 1000, 1000, 0.05, varcorr=FALSE, counter=FALSE, plot=TRUE)

# ID signif PCs and Loadings (manual as I cant find a good way to extract this from perm_results)
sig_pc_idx <- c(1,2,3,4) # the signif PCs
sig_loadings_per_pc <- list(
  Comp.1 = c(1,2,3,4,5,7,10), # temp windows, precip windows, sand, silt
  Comp.2 = c(7,8,10), # sand, clay, silt
  Comp.3 = c(6,9), # WTD and coarse frags
  Comp.4 = c(4,5) # precip windows
  
)
# Choose a PCA to save...
saveRDS(tmean_pheno_pca, "./outputs/rds-objects/a_holo_x_psoro_emo_pca.rds")

# After PCA, attach labels to scores for downstream use
scores_df <- as.data.frame(tmean_pheno_pca$scores)
scores_df$species <- species_labels

loadings_df <- as.data.frame(tmean_pheno_pca$loadings[, 1:2])
loadings_df$feature <- rownames(loadings_df)
# scale loadings for better visualization
scale_factor <- max(abs(scores_df[, 1:2])) * 0.8
loadings_df$PC1 <- loadings_df[, 1] * scale_factor
loadings_df$PC2 <- loadings_df[, 2] * scale_factor

species_colors <- c("Anthophora hololeuca" = "#2A9D8F",   # orange
                    "Psorothamnus emoryi"  = "#8338EC")   # blue

ggplot() +
  geom_point(data = scores_df, aes(x = Comp.1, y = Comp.2, color = species), alpha = 0.7, size = 2) +
  scale_color_manual(values = species_colors, name = "Species") +
  geom_segment(data = loadings_df, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  geom_text_repel(data = loadings_df, aes(x = PC1, y = PC2, label = feature),
                  color = "black", size = 3) +
  labs(x = "PC 1 (31.3%)", y = "PC 2 (26.1%)",
       title = "PCA Biplot: Scores and Loadings") +
  theme_minimal() +
  coord_equal()

# Split scores by species using your existing scores_df
climate_bee <- scores_df |> 
  filter(species == "Anthophora hololeuca") |> 
  #select(Comp.1, Comp.2, Comp.3, Comp.4) |>
  select(all_of(sig_pc_idx)) |> # update with perm changes, extract only signif PCs
  as.matrix()

climate_plant <- scores_df |> 
  filter(species == "Psorothamnus emoryi") |> 
  #select(Comp.1, Comp.2, Comp.3, Comp.4) |>
  select(all_of(sig_pc_idx)) |> # update with perm changes, extract only signif PCs
  as.matrix()

# Build individual hypervolumes: 
# confirm that we may use the number of dimensions provided by significant PCs given the number of observations (Blonder et al. 2018)
n_bee <- log(nrow(climate_bee)) 
n_plant <- log(nrow(climate_plant))
n_bee > length(sig_pc_idx) # check
n_plant > length(sig_pc_idx) # check
# I chose to use the default settings for samples.per.point. Could Increase for pub results
hv_bee <- hypervolume(climate_bee, name = "Anthophora hololeuca") #,samples.per.point = ceiling((10^(3 + sqrt(ncol(climate_bee))))/nrow(climate_bee)))
hv_plant <- hypervolume(climate_plant, name = "Psorothamnus emoryi")#,samples.per.point = ceiling((10^(3 + sqrt(ncol(climate_plant))))/nrow(climate_plant)))
saveRDS(hv_bee, "./outputs/rds-objects/a_holo_hv_w_p_emo_data.rds")
saveRDS(hv_plant, "./outputs/rds-objects/p_emo_hv_w_a_holo_data.rds")
# Step 1) Test if the niches are significantly different from one another, report pvalue
niche_diff_result <- test_niche_diff(hv_bee, hv_plant, 
                                     climate_bee, climate_plant, 
                                     n_boot = 20, n_cores = 10)

# Step 2) Generate overlap % between hypervolumes, and give a CI on this percentage given bootstraps of single hypervolumes overlapped.
overlap_result <- eval_overlap_w_CIs(hv_bee, hv_plant, climate_bee, climate_plant, 
                                     n_boot = 20, n_cores = 10)

# Step 3) Visualize the result 
label_lookup <- c(
  "mean_tmean_7d"      = "Mean Temp (7d)",
  "mean_tmean_30d_log"     = "Mean Temp (30d)",
  "mean_tmean_90d_log"     = "Mean Temp (90d)",
  "cum_prcp_90d_sqrt"  = "Cumulative Precip (90d)",
  "cum_prcp_180d_sqrt" = "Cumulative Precip (180d)",
  "WTD_abs_sqrt"       = "Water Table Depth",
  "sand"               = "Sand Content",
  "cfvo"               = "Coarse Fragments",
  "clay"               = "Clay Content",
  "silt"               = "Silt Content"
)

plots <- plot_pca_overlap(hv_bee, hv_plant, # really these are just to get names for bootstrap locations
                 pca_in = tmean_pheno_pca, 
                 species_labels, label_lookup = label_lookup, # this is to grab loadings and PC contributions...
                 sig_pc_idx = sig_pc_idx, # which axes are we using (perm test determines...)
                 sig_loadings_per_pc = sig_loadings_per_pc, # which loadings are worth noting? 
                 kde_smooth = 1, niche_diff_result, overlap_result, confidence_vals = c(0.75, 0.95))

# these take awhile to load since kernel density plotting is slow...I'll comment out the extra ones.
plots$all_vars$PC1_PC2
ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC1xPC2.png", height = 8, width = 8)
# plots$all_vars$PC1_PC3
# ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC1xPC3.png", height = 8, width = 8)
# plots$all_vars$PC1_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC1xPC4.png", height = 8, width = 8)
# plots$all_vars$PC2_PC3
# ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC2xPC3.png", height = 8, width = 8)
# plots$all_vars$PC2_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC2xPC4.png", height = 8, width = 8)
# plots$all_vars$PC3_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/all_vars_niche_overlap_envelopes_75_95_PC3xPC4.png", height = 8, width = 8)
# 
# plots$sig_vars_only$PC1_PC2
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC1xPC2.png", height = 8, width = 8)
# plots$sig_vars_only$PC1_PC3
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC1xPC3.png", height = 8, width = 8)
# plots$sig_vars_only$PC1_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC1xPC4.png", height = 8, width = 8)
# plots$sig_vars_only$PC2_PC3
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC2xPC3.png", height = 8, width = 8)
# plots$sig_vars_only$PC2_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC2xPC4.png", height = 8, width = 8)
# plots$sig_vars_only$PC3_PC4
# ggsave("./outputs/figures/a_holo_x_psoro_emo/sig_vars_niche_overlap_envelopes_75_95_PC3xPC4.png", height = 8, width = 8)

# save the overlap info
overlap_save <- list(niche_diff_result = niche_diff_result, 
                     overlap_result = overlap_result)

saveRDS(overlap_save, "./outputs/rds-objects/a_holo_x_emo_overlap_stats.rds")

