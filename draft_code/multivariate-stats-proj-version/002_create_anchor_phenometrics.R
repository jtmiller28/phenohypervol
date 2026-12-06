### Title: Comparable Phenometric anchors
### Author: JT Miller

## Purpose: To address the question: How does this overlap in phenological niche change flowering availability for A. hololeuca across its distribution overtime?
## I need to somehow create 'anchor' dates to use as the basis for projecting the phenohypervolumes into geographic space
## To do this, we need to clean the bee data, then cluster the data based on geographic location, then pick like years to create 
## range wide phenometric estimates for. We'll use the 50th percentile as it tends to be the most robust (Belitz et al. 2023)

## Libraries
library(terra)
library(tidyverse)
library(hypervolume)
library(tidyterra)
library(ggplot2)
library(patchwork)
library(parallel)
library(doParallel)
library(factoextra)
library(pvclust)
library(cluster)
library(vegan)
library(phenesse)
library(gridExtra)
library(grid)

## Step 1) Clean the bee data for proper phenometric calculation (refer to Belitz et al. 2023 for details)
# Load bee data
a_holo_w_env <- readRDS("./outputs/rds-objects/a_holo_data_w_env.rds")
# remove first day of months which can represent aggregation artifacts 
phen_data <- a_holo_w_env  %>% 
  filter(!(source %in% c("occurrence", "specimen") & day == 1))
# round data to reduce coordinate percision 
phen_data <- phen_data |> 
  mutate(roundedLongitude = round(longitude, 2), 
         roundedLatitude = round(latitude, 2))
# downsample to maximum of 3 records per Day Of Year within a year (a different form a reducing bias as now we're working within years)
phen_data <- phen_data %>% 
  group_by(year,roundedLongitude, roundedLatitude,dayOfYear) %>% 
  dplyr::slice_sample(n = 3) |> 
  ungroup()

# remove occs that fall outside of the spring pheno range for this study (Jan-Jul)
phen_data <- phen_data |> 
  filter(month %in% c(1:7))

# calc number of sampling days and unique day of years within a year
phen_data_summary <- phen_data %>%
  group_by(year) %>%
  summarize(n = n(), n_distinct_doys = n_distinct(dayOfYear)) |> 
  ungroup()

# Require there to be at least 5 distinct sample day of years and 7 obs of the bee (Belitz et al. 202X, Best Practices Paper)
sampling_years <- phen_data_summary |> 
  filter(n >= 7 & n_distinct_doys >= 5)

# Step 2) Determine which years are the most comparable
filtered_data <- phen_data %>%
  filter(year %in% sampling_years$year)

## I decided to use the clustering methods we learned from class to try and do this part
## there might be better ways, but I figured it'd provide at least one way of thinking 
## about these data...
# Summarize years, take some simple stats, and compute Euclidean distance between these summary stats to run some clustering on
year_summary <- filtered_data %>%
  group_by(year) %>%
  summarize(mean_lat = mean(latitude), # very basic...
            mean_lon = mean(longitude),
            sd_lat = sd(latitude), # an attempt to capture some variation...
            sd_lon = sd(longitude)) %>%
  column_to_rownames("year")

year_summary_scaled <- scale(year_summary)
dist_obj <- dist(year_summary_scaled, method = "euclidean") # Im using Euclidean dist here, possibly could use others but I think outliers are important when considering which years will make reliable estimates so it makes the most sense to me at least

# Use Polythetic Agglomerative Hierarchical Clustering (PAHC)
singleTree<-hclust(dist_obj, method = "single")
completeTree<-hclust(dist_obj, method = "complete")
centroidTree<-hclust(dist_obj, method = "centroid")
medianTree<-hclust(dist_obj, method = "median")
averageTree<-hclust(dist_obj, method = "average")
wardTree<-hclust(dist_obj, method = "ward.D2")
par(mfrow=c(2,3))
plot(singleTree)
plot(completeTree)
plot(centroidTree)
plot(medianTree)
plot(averageTree)
plot(wardTree)
# look at how well supported these clusters are...
# first, calculate the agglomerative coefficient
ag1<-coef.hclust(singleTree)
ag2<-coef.hclust(completeTree)
ag3<-NA
ag4<-NA
ag5<-coef.hclust(averageTree)
ag6<-coef.hclust(wardTree)
## now put it into a table 
methods<-c("single","complete","centroid", "median", "average", "ward")
agc<-round(c(ag1,ag2,ag3,ag4,ag5,ag6),2)
agcTable<-data.frame(methods,agc)
print(agcTable)
# next, calc Cophenetic correlation coefficient
cc1<-cor(dist_obj,cophenetic(singleTree))
cc2<-cor(dist_obj,cophenetic(completeTree))
cc3<-cor(dist_obj,cophenetic(centroidTree))
cc4<-cor(dist_obj,cophenetic(medianTree))
cc5<-cor(dist_obj,cophenetic(averageTree))
cc6<-cor(dist_obj,cophenetic(wardTree))
cophCor<-round(c(cc1,cc2,cc3,cc4,cc5,cc6),2)

## Let’s put the cophenetic correlation coefficient and the agglomerative coefficient in a table together:
methods<-c("single","complete","centroid", "median", "average", "ward")
dendrogramTable<-data.frame(methods,cophCor,agc)
dendrogramTable
# these results suggest we should use Average, as Cophetic correlation is highest, suggesting that it resembles the structure of the data the best

# Check bootstraps..
## distance function which returns an object of class “dist”. Here we do it for jaccard.
custom <- function(x){ 
  x <- t(as.matrix(x))
  res <- vegdist(x, method = "euclidean") #you can use jaccard, Bray-Curtis, gower, etc
  as.dist(res)
}
boot3<-pvclust(t(year_summary_scaled ), method.hclust="average",method.dist=custom,iseed=22, nboot=1000)
png("./outputs/figures/candidate-year-pahc.png")
plot(boot3)
pvrect(boot3, alpha=0.95, pv="au")
dev.off()
# Use Polythetic Divisive Hierarchical Clustering (PDHC)

diTree <- diana(dist_obj)
plot(diTree, which.plots = 2)
di_df <- data.frame(divisive_coefficient = round(diTree$dc,2),#diTree$dc is the divisive coefficient
                    cophenetic_correlation = round(cor(dist_obj, cophenetic(diTree)),2))
di_df

### Among the clusters, It appears that ((2016,2020), (1995, 2019)) are consistently retrieved between both PAHC & PDHC
### Still, I like adding 2012 as it was recovered in PAHC, so I'll be using that year as well. 
### therefore Im choosing these as the 5 years to measure phenometrics on. This could probably be developed further when 
### I actually go to publish this...
phen_data_f <- phen_data |> filter(year %in% c(1995, 2012, 2016, 2019, 2020))
# use phenessee to estimate the 50th percentile
median_est <- phen_data_f %>% 
  group_by(year) %>% 
  group_modify(~ broom::tidy(phenesse::quantile_ci(observations = .x$dayOfYear, percentile = 0.50, bootstraps=10000)))

# format to readable
median_est <- median_est %>%
  filter(column == "estimate") %>% 
  dplyr::select(mean, year) %>% 
  rename(median_doy = mean) %>% ungroup()

saveRDS(median_est, "./outputs/rds-objects/a_holo_range_phenometric_median_estimates.rds")


# make a table fig for each summary
median_est_table <- median_est
names(median_est_table)[names(median_est_table) == "median_doy"] <- "Day Of Year"

table_grob <- tableGrob(
  median_est_table,
  rows = NULL,
  theme = ttheme_minimal(
    core = list(
      fg_params = list(hjust = 0.5, x = 0.5, fontsize = 12),
      bg_params = list(fill = "white", col = NA)
    ),
    colhead = list(
      fg_params = list(fontface = "bold", hjust = 0.5, x = 0.5, fontsize = 12),
      bg_params = list(fill = "grey90", col = NA)
    )
  )
)

title_grob <- textGrob(
  "Annual 50th Percentile Estimate of Bee Activity",
  gp = gpar(fontsize = 16, fontface = "bold")
)

png(
  filename = "./outputs/figures/annual_bee_activity_median_est.png",
  width = 1800,
  height = 700,
  res = 200
)

grid.arrange(
  title_grob,
  table_grob,
  ncol = 1,
  heights = c(0.15, 0.85)
)

dev.off()

pahc_table <- dendrogramTable
names(pahc_table )[names(pahc_table ) == "cophCor"] <- "Cophetic Correlation"
names(pahc_table )[names(pahc_table ) == "agc"] <- "Agglomerative Correlation"

table_grob <- tableGrob(
  pahc_table,
  rows = NULL,
  theme = ttheme_minimal(
    core = list(
      fg_params = list(hjust = 0.5, x = 0.5, fontsize = 12),
      bg_params = list(fill = "white", col = NA)
    ),
    colhead = list(
      fg_params = list(fontface = "bold", hjust = 0.5, x = 0.5, fontsize = 12),
      bg_params = list(fill = "grey90", col = NA)
    )
  )
)

title_grob <- textGrob(
  "Polythetic Agglomerative Hierarchical Clustering Summary",
  gp = gpar(fontsize = 16, fontface = "bold")
)

png(
  filename = "./outputs/figures/PAHC_summary.png",
  width = 1800,
  height = 700,
  res = 200
)

grid.arrange(
  title_grob,
  table_grob,
  ncol = 1,
  heights = c(0.15, 0.85)
)

dev.off()


