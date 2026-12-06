### Title: Build Tables and Figures
### Author: JT Miller

## Purpose: Create some synthesis tables to keep myself sane while comparing things.
library(dplyr)
library(knitr)
library(kableExtra)
library(colorblindr)
library(flextable)

# Load overlap stats
a_holo_x_emo_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_emo_overlap_stats.rds")
a_holo_x_spi_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_spi_overlap_stats.rds")
a_holo_x_arb_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_arb_overlap_stats.rds")
a_holo_x_fre_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_fre_overlap_stats.rds")
a_holo_x_pol_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_pol_overlap_stats.rds")
a_holo_x_sch_overlap_stats <- readRDS("./outputs/rds-objects/a_holo_x_sch_overlap_stats.rds")

# functions for extracting info from the lists 
extract_all_vals <- function(stats_list) {
  niche_diff <- stats_list[[1]]
  overlap    <- stats_list[[2]]
  list(
    sorensen_obs          = overlap$sorensen_obs,
    sorensen_ci           = overlap$sorensen_ci,
    bee_unique_frac_obs   = overlap$bee_unique_frac_obs,
    bee_unique_frac_ci    = overlap$bee_unique_frac_ci,
    plant_unique_frac_obs = overlap$plant_unique_frac_obs,
    plant_unique_frac_ci  = overlap$plant_unique_frac_ci,
    bee_total_volume_obs  = overlap$bee_total_volume_obs,
    bee_total_volume_ci   = overlap$bee_total_volume_ci,
    plant_total_volume_obs= overlap$plant_total_volume_obs,
    plant_total_volume_ci = overlap$plant_total_volume_ci,
    intersection_volume_obs = overlap$intersection_volume_obs,
    intersection_volume_ci  = overlap$intersection_volume_ci,
    centroid_distance_obs = overlap$centroid_distance_obs,
    centroid_distance_ci  = overlap$centroid_distance_ci,
    p_value               = niche_diff$p_values$sorensen
  )
}

# create a significance labler
sig_flag <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# obs[ci] formatter
fmt <- function(obs, ci, d = 3) {
  sprintf(paste0("%.", d, "f [%.", d, "f\u2013%.", d, "f]"), obs, ci[1], ci[2])
}

# create df
comparisons <- list(
  emo = a_holo_x_emo_overlap_stats,
  spi = a_holo_x_spi_overlap_stats,
  sch = a_holo_x_sch_overlap_stats,
  fre = a_holo_x_fre_overlap_stats,
  pol = a_holo_x_pol_overlap_stats,
  arb = a_holo_x_arb_overlap_stats
)

# extract using lapply
extracted <- lapply(comparisons, extract_all_vals)

# create a tibble of names + extracted comparisons
df <- tibble(
  species      = c("A. hololeuca \u00d7 P. emoryi", "A. hololeuca \u00d7 P. spinosum", "A. hololeuca \u00d7 P. schottii","A. hololeuca \u00d7 P. arborescens", 
                   "A. hololeuca \u00d7 P. fremontii", "A. hololeuca \u00d7 P. polydenius"),
  sorensen     = sapply(extracted, \(x) fmt(x$sorensen_obs, x$sorensen_ci)),
  p_value      = sapply(extracted, \(x) paste0(signif(x$p_value, 3), " ", sig_flag(x$p_value))),
  bee_unique   = sapply(extracted, \(x) fmt(x$bee_unique_frac_obs, x$bee_unique_frac_ci)),
  plant_unique = sapply(extracted, \(x) fmt(x$plant_unique_frac_obs, x$plant_unique_frac_ci)),
  bee_volume   = sapply(extracted, \(x) fmt(x$bee_total_volume_obs, x$bee_total_volume_ci, d = 1)),
  plant_volume = sapply(extracted, \(x) fmt(x$plant_total_volume_obs, x$plant_total_volume_ci, d = 1)),
  intersection = sapply(extracted, \(x) fmt(x$intersection_volume_obs, x$intersection_volume_ci, d = 1)),
  centroid     = sapply(extracted, \(x) fmt(x$centroid_distance_obs, x$centroid_distance_ci, d = 1))
  
)
# flextables border for table
border_v <- officer::fp_border(color = "gray50", width = 0.75)

# build flextable
tbl <- flextable(df) |>
  set_header_labels(
    species      = "Species Comparison",
    sorensen     = "S\u00f8rensen",       # weird way of putting hash through o
    p_value = "Niche Differentiation p-value",
    bee_unique   = "Bee Unique",
    plant_unique = "Plant Unique",
    bee_volume   = "Bee Total",
    plant_volume = "Plant Total",
    intersection = "Intersection",
    centroid     = "Distance"
  ) |>
  # spanner (header row labels and col widths)
  add_header_row(
    values = c("", "Niche Similarity", "Niche Dissimilarity", "Volumes", "Centroid Distance"),
    colwidths = c(1, 1, 3, 3, 1)
  ) |>
  # create formatting for table
  bold(part = "header") |>
  italic(j = 1, part = "body") |>
  align(align = "center", part = "all") |>
  align(j = 1, align = "left", part = "all") |>
  # give border requires
  border_remove() |>
  hline_top(part = "header", border = officer::fp_border(width = 1.5)) |>
  hline(i = 1, part = "header", border = officer::fp_border(width = 0.75)) |>
  hline_bottom(part = "header", border = officer::fp_border(width = 0.75)) |>
  hline_bottom(part = "body",   border = officer::fp_border(width = 1.5)) |>
  # add dividers
  vline(j = c(1, 2, 5, 8), border = border_v, part = "body") |>
  vline(j = c(1, 2, 5, 8), border = border_v, part = "header", i = 2) |>  # column label row only
  vline(j = c(1,2,5,8),        border = border_v, part = "header", i = 1) |>  # spanner row — only unmerged cols
  # col widths (autofit since that was what the example had)
  autofit() |>
  # add some info to explain
  add_footer_lines("Values shown as observed [95% CI]. Significance: *** p < 0.001, ** p < 0.01, * p < 0.05, ns = not significant.") |>
  italic(part = "footer") |>
  fontsize(part = "footer", size = 8) |>
  set_caption("Phenological Niche Overlap Analysis")

# Save png, make sure webshot is FALSE because cluster doesnt have chrome
save_as_image(tbl, path = "./outputs/figures/Phenological_Niche_Overlap_Table.png",
              res = 300, webshot = FALSE)
################################################################################


### Create time-series shifts overtime plot

# load all the cell counts from annual_synchrony outs
psoro_spi_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-spi-sympatry-cell-counts.rds")
psoro_emo_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-emo-sympatry-cell-counts.rds")
psoro_arb_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-arb-sympatry-cell-counts.rds")
psoro_fre_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-fre-sympatry-cell-counts.rds")
psoro_pol_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-pol-sympatry-cell-counts.rds")
psoro_sch_sympatry_cell_counts <- readRDS("/blue/guralnick/millerjared/phenohypervol/outputs/rds-objects/psoro-sch-sympatry-cell-counts.rds")

# add sp. pair labels
psoro_spi_sympatry_cell_counts <- psoro_spi_sympatry_cell_counts |> mutate(plant = "P. spinosum")
psoro_emo_sympatry_cell_counts <- psoro_emo_sympatry_cell_counts |> mutate(plant = "P. emoryi")
psoro_arb_sympatry_cell_counts <- psoro_arb_sympatry_cell_counts |> mutate(plant = "P. arborescens")
psoro_fre_sympatry_cell_counts <- psoro_fre_sympatry_cell_counts |> mutate(plant = "P. fremontii")
psoro_pol_sympatry_cell_counts <- psoro_pol_sympatry_cell_counts |> mutate(plant = "P. polydenius")
psoro_sch_sympatry_cell_counts <- psoro_sch_sympatry_cell_counts |> mutate(plant = "P. schottii")

# bind them
psoro_sympatry_cell_counts <- rbind(psoro_emo_sympatry_cell_counts, psoro_spi_sympatry_cell_counts, 
                                    psoro_arb_sympatry_cell_counts, psoro_fre_sympatry_cell_counts, 
                                    psoro_pol_sympatry_cell_counts, psoro_sch_sympatry_cell_counts)


# color pal (palette okabeito is color blind friendly so this might be useful)
species_colors <- c(
  "P. spinosum" = palette_OkabeIto[1],
  "P. emoryi"   = palette_OkabeIto[2],
  "P. arborescens" = palette_OkabeIto[3],
  "P. fremontii" = palette_OkabeIto[4],
  "P. polydenius" = palette_OkabeIto[5], 
  "P. schottii" = palette_OkabeIto[6]
)
 
# make cell count plots 
sympatry_plot <- ggplot(psoro_sympatry_cell_counts,
                        aes(x = factor(year), y = boot_median, group = plant)) +
  geom_line(aes(color = plant), # adds a trend line
            position = position_dodge(width = 0.6),
            size = 0.5,
            alpha = 0.4) + 
  geom_errorbar(aes(ymin = boot_ci_lower_95, ymax = boot_ci_upper_95,
                    color = plant),
                width = 0.2, linewidth = 0.6,
                position = position_dodge(width = 0.6)) +
  geom_errorbar(aes(ymin = boot_ci_lower_50, ymax = boot_ci_upper_50,
                    color = plant),
                width = 0, linewidth = 1.2,
                position = position_dodge(width = 0.6)) +
  geom_point(aes(fill = plant),
             shape = 21, color = "grey30", size = 4,
             position = position_dodge(width = 0.6)) +
  scale_fill_manual(values = species_colors, name = "Plant Species") +
  scale_color_manual(values = species_colors, name = "Plant Species") +
  scale_y_continuous(labels = scales::comma) +
  labs(
    x        = "Year",
    y        = "Number of cells with overlapping phenology hypervolumes",
    title    = "Annual Realized Phenological Niche Overlap between A. hololeuca and Indigo Bushes",
    subtitle = "Point = bootstrap median | Bars = 50% and 95% bootstrap intervals"
  ) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(size = 10),
    legend.position = "bottom"
  )
sympatry_plot

ggsave(
  "/blue/guralnick/millerjared/phenohypervol/outputs/figures/psoros-sympatry-cell-counts.png",
  plot   = sympatry_plot,
  width  = 12,
  height = 7,
  dpi    = 600
)


### PCA Variance Explained and Variable Contribution Table

# this is a table I settled on after lots of debugging...its difficult to do it non-manually
# so I used the navigator LLM model to format each of these df sections from output PCA data.
pca_df_emo <- data.frame(
  `Species Pair` = rep("P. emoryi × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "31.3% [29.5–33.7]",
    "26.1% [24.2–27.2]",
    "14.7% [13.8–15.9]",
    "12.9% [11.5–13.9]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.439), 30 d (+0.467), 90 d (+0.469); ",
      "precipitation: 90 d (−0.394), 180 d (−0.276); ",
      "sand (+0.220); silt (−0.242)"
    ),
    "Sand (−0.566); clay (+0.532); silt (+0.493)",
    "Water-table depth (+0.623); coarse fragments (+0.635)",
    "Precipitation: 90 d (+0.509); 180 d (+0.640)"
  ),
  
  `Axis Interpretation` = c(
    "Temperature and precipitation gradient",
    "Soil-texture gradient",
    "Hydrology through Soil gradient",
    "Precipitation gradient"
  ),
  
  check.names = FALSE
)

pca_df_spi <- data.frame(
  `Species Pair` = rep("P. spinosum × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "34.6% [32.8–37.2]",
    "24.4% [22.4–26.1]",
    "15.6% [14.5–16.6]",
    "11.1% [9.8–12.4]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.462), 30 d (+0.486), 90 d (+0.481); ",
      "precipitation: 90 d (−0.384), 180 d (−0.251); ",
      "sand (−0.201); clay (+0.204)"
    ),
    "Sand (+0.592); clay (−0.491); silt (−0.541)",
    "Water-table depth (−0.687); coarse fragments (−0.694)",
    "Precipitation: 180 d (+0.749)"
  ),
  
  `Axis Interpretation` = c(
    "Temperature and precipitation gradient",
    "Soil-texture gradient",
    "Hydrology through Soil gradient",
    "Long-term precipitation gradient"
  ),
  check.names = FALSE
)

pca_df_sch <- data.frame(
  `Species Pair` = rep("P. schottii × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "30.6% [29.0–32.6]",
    "25.4% [23.5–26.9]",
    "14.6% [13.7–15.8]",
    "12.9% [12.0–13.6]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.359), 30 d (+0.406), 90 d (+0.444); ",
      "precipitation: 90 d (−0.392), 180 d (−0.355); ",
      "sand (−0.293); clay (+0.312); silt (+0.206)"
    ),
    paste0(
      "Temperature: 7 d (+0.323), 30 d (+0.337), 90 d (+0.251); ",
      "sand (+0.514); clay (−0.398); silt (−0.493)"
    ),
    "Precipitation: 90 d (+0.493); 180 d (+0.520)",
    "Water-table depth (+0.594); coarse fragments (+0.535)"
  ),
  `Axis Interpretation` = c(
    "Temperature and precipitation gradient",
    "Soil-texture gradient",
    "Precipitation gradient",
    "Hydrology through Soil gradient"
  ),
  
  
  check.names = FALSE
)

pca_df_arb <- data.frame(
  `Species Pair` = rep("P. arborescens × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "35.9% [33.4–38.7]",
    "20.7% [18.8–22.9]",
    "14.3% [12.8–15.7]",
    "11.2% [10.1–12.3]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.385), 30 d (+0.430), 90 d (+0.448); ",
      "precipitation: 90 d (−0.249), 180 d (−0.230); ",
      "water-table depth (−0.217); sand (−0.326); clay (+0.315); ",
      "coarse fragments (−0.243); silt (+0.197)"
    ),
    paste0(
      "Precipitation: 90 d (−0.324); water-table depth (+0.324); ",
      "sand (+0.474); silt (−0.436)"
    ),
    "Precipitation: 90 d (+0.469); 180 d (+0.542)",
    "No individual variable loadings were significant."
  ),
  `Axis Interpretation` = c(
    "Temperature and soil-texture gradient",
    "Soil-texture and hydrology gradient",
    "Precipitation gradient",
    ""
  ),
  
  check.names = FALSE
)

pca_df_fre <- data.frame(
  `Species Pair` = rep("P. fremontii × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "33.7% [31.2–37.5]",
    "24.2% [21.4–26.3]",
    "13.0% [11.8–14.9]",
    "11.4% [9.5–12.6]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.419), 30 d (+0.463), 90 d (+0.469); ",
      "precipitation: 90 d (−0.334), 180 d (−0.301); ",
      "clay (+0.256); coarse fragments (−0.209)"
    ),
    "Sand (+0.576); clay (−0.433); silt (−0.509)",
    "Water-table depth (−0.539); coarse fragments (−0.564)",
    "No individual variable loadings were significant."
  ),
  `Axis Interpretation` = c(
    "Temperature and precipitation gradient",
    "Soil-texture gradient",
    "Hydrology through soil gradient",
    ""
  ),
  
  check.names = FALSE
)

pca_df_pol <- data.frame(
  `Species Pair` = rep("P. polydenius × A. hololeuca", 4),
  
  PC = c("PC1", "PC2", "PC3", "PC4"),
  
  `Variance Explained` = c(
    "32.6% [30.8–35.7]",
    "24.2% [21.7–26.3]",
    "14.0% [12.5–15.8]",
    "11.3% [9.8–12.6]"
  ),
  
  `Significant Variable Loadings` = c(
    paste0(
      "Temperature: 7 d (+0.445), 30 d (+0.480), 90 d (+0.481); ",
      "precipitation: 90 d (−0.265), 180 d (−0.242); ",
      "water-table depth (−0.248); coarse fragments (−0.270)"
    ),
    "Sand (+0.591); clay (−0.473); silt (−0.497)",
    paste0(
      "Precipitation: 90 d (+0.484), 180 d (+0.589); ",
      "water-table depth (−0.476)"
    ),
    "No individual variable loadings were significant."
  ),
 
  `Axis Interpretation` = c(
    "Temperature gradient",
    "Soil-texture gradient",
    "Precipitation and soil hydrology gradient",
    ""
  ),
  
  check.names = FALSE
)



# stack species-pair sections before creating the flextable
pca_df_all <- rbind(
  pca_df_emo,
  pca_df_spi, 
  pca_df_sch, 
  pca_df_arb, 
  pca_df_fre, 
  pca_df_pol
  
)

# declare border
border_v <- officer::fp_border(color = "gray50", width = 0.75)

# create dividers by sp. pairs
species_divider_rows <- seq(
  from = 4,
  to = nrow(pca_df_all) - 4,
  by = 4
)

pca_tbl <- flextable(pca_df_all) |>
  set_header_labels(
    `Species Pair` = "Species Comparison",
    PC = "Principal Component",
    `Variance Explained` = "Variance Explained (%)",
    `Significant Variable Loadings` = "Significant Loadings",
    `Axis Interpretation` = "Environmental Interpretation"
  ) |>
  
  # merge each consecutive four-row species-pair block
  merge_v(j = "Species Pair", part = "body") |>
  
  bold(part = "header") |>
  italic(j = "Species Pair", part = "body") |>
  align(align = "center", part = "header") |>
  align(
    j = c("Species Pair", "PC", "Variance Explained"),
    align = "center",
    part = "body"
  ) |>
  align(
    j = c("Significant Variable Loadings", "Axis Interpretation"),
    align = "left",
    part = "body"
  ) |>
  valign(valign = "center", part = "all") |>
  
  border_remove() |>
  hline_top(part = "header", border = officer::fp_border(width = 1.5)) |>
  hline_bottom(part = "header", border = officer::fp_border(width = 0.75)) |>
  
  # full-width divider after each species comparison
  hline(
    i = species_divider_rows,
    part = "body",
    border = officer::fp_border(color = "gray30", width = 1.25)
  ) |>
  
  hline_bottom(
    part = "body",
    border = officer::fp_border(width = 1.5)
  ) |>
  
  # vertical dividers between columns
  vline(
    j = c(1, 2, 3, 4),
    border = border_v,
    part = "body"
  ) |>
  vline(
    j = c(1, 2, 3, 4),
    border = border_v,
    part = "header"
  ) |>
  
  width(j = "Species Pair", width = 1.25) |>
  width(j = "PC", width = 0.75) |>
  width(j = "Variance Explained", width = 1.2) |>
  width(j = "Significant Variable Loadings", width = 3.1) |>
  width(j = "Axis Interpretation", width = 2.8) |>
  
  fontsize(size = 8.5, part = "body") |>
  fontsize(size = 9, part = "header") |>
  padding(padding = 3, part = "all") |>
  
  add_footer_lines(
    "Only PCs with eigenvalues exceeding the permutation-based null distribution are shown. Values are variance explained [95% bootstrap CI]. Positive and negative signs indicate loading direction."
  ) |>
  italic(part = "footer") |>
  fontsize(part = "footer", size = 7.5) |>
  
  set_caption("Permutation-tested PCA summary of environmental and phenological variables")


## save!
save_as_image(
  pca_tbl,
  path = "./outputs/figures/PCA_Permutation_Summary_Table.png",
  res = 300,
  webshot = FALSE
)

