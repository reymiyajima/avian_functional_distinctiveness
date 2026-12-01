# this scipt contains code to find species centroids during june through august (i.e., when northern hemisphere migrants are on their breeding ranges and southern hemisphere migrantsare not) and december through feburary (i.e., when northern hemisphere migrants are on their non-breeding ranges and southern hemisphere migrants are breeding).

# libraries ---------------------------------------------------------------

# geospatial 
library(terra)
library(tidyterra)
library(sf)
library(tmap)

# analysis
library(glmmTMB)
library(DHARMa)

# data manipulation
library(tidyverse)

# visualization
library(ggplot2)
library(ggthemes)

# misc
library(tictoc)
library(beepr)

# data --------------------------------------------------------------------

# species rasters

ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif") # jun-aug

df_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif") # dec-feb

# migrant list
migrant_id <- read.csv("./chapter_1/data/migrant_id/migrant_id_final.csv") %>%
  dplyr::pull(species) # 1945 species

# resident list
resident_id <- setdiff(names(ja_rast), migrant_id) # 8376 species

# species distinctiveness values

# jun-aug
ja_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds") %>% 
  apply(2,mean,na.rm = TRUE) 

# dec-feb
df_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds") %>% 
  apply(2,mean,na.rm = TRUE) 

# global
gl_fdist <- read.csv("./chapter_1/data/functional_distinctiveness_values/global_distinctiveness_values.csv") %>% 
  dplyr::pull(global_distinctiveness)

# zoogeographic realms pool
ja_pool <- readRDS('./chapter_1/data/ja_pools_list_updated.rds')

df_pool <- readRDS('./chapter_1/data/ja_pools_list_updated.rds')

# data prep ---------------------------------------------------------------
# time to run this section: 2.7 hours

# get centroid of species ranges for both time periods

# first, convert species rasters to polygons then find centroid

tic()

ja_cen_ls <- list()
df_cen_ls <- list()

for (i in 1:nlyr(ja_rast)) {
  # jun-aug
  ja_cen_ls[[i]] <- ja_rast[[i]] %>% 
    subst(0, NA) %>% # convert zeros to NAs
    as.polygons() %>% 
    centroids(inside = TRUE) %>% 
    crds()
  
  # dec-feb
  df_cen_ls[[i]] <- df_rast[[i]] %>% 
    subst(0, NA) %>% # convert zeros to NAs
    as.polygons() %>% 
    centroids(inside = TRUE) %>% 
    crds()
  
}
toc();beep() # each time period takes about an hour 

# manipulate data into the proper format (i.e., long format) for this analysis

# create dataframe with species values

fdist_values <- data.frame(ja_fdist,
                           df_fdist,
                           gl_fdist) %>% 
  dplyr::mutate(
    # take average between two time periods
    al_fdist = rowMeans(select(.,
                               ja_fdist,
                               df_fdist)),
    # take difference between two time periods
    local_diff = ja_fdist - df_fdist,
    # take difference between global and local
    glo_diff = gl_fdist - al_fdist
  )


# turn list into df
cent_ls <- list(ja_cen_ls,
                df_cen_ls)

# create list to store new data frames in 
cent_df <- list() 
for (i in 1:2) {
  
  cent_df[[i]] <- do.call(rbind,
                          cent_ls[[i]]) 
  }

# final data frame used for plotting and analysis
sp_cent_df <- do.call(cbind,
                      cent_df) %>% 
  cbind(names(ja_rast)) %>%
  as.data.frame() %>% 
  rename("ja_long" = 1,
         "ja_lat" = 2,
         "df_long" = 3,
         "df_lat" = 4,
         "species" = 5) %>% 
    # bind on distinctiveness values
    cbind(fdist_values) %>% 
    dplyr::mutate(
      # convert long & lat to numberic
      ja_long = as.numeric(ja_long),
      ja_lat = as.numeric(ja_lat),
      df_long = as.numeric(df_long),
      df_lat = as.numeric(df_lat),
      # difference between centroids
      cent_diff = ja_lat - df_lat,
      # bin centroids into lat groups
      ja_lat_bin = case_when(
        # northern hemisphere
        ja_lat > 0 & ja_lat <= 30  ~ "0 - 30",
        ja_lat > 30 & ja_lat <= 60 ~ "30 - 60",
        ja_lat > 60 & ja_lat <= 90 ~ "60 - 90",
        # # southern hemisphere
        ja_lat < 0 & ja_lat >= -30  ~ "-30 - 0",
        ja_lat < -30 & ja_lat >= -60 ~ "-60 - -30",
        ja_lat < -60 & ja_lat >= -90 ~ "-90 - -60",
        TRUE ~ NA),
      df_lat_bin = case_when(
        # northern hemisphere
        df_lat > 0 & df_lat <= 30  ~ "0 - 30",
        df_lat > 30 & df_lat <= 60 ~ "30 - 60",
        df_lat > 60 & df_lat <= 90 ~ "60 - 90",
        # southern hemisphere
        df_lat < 0 & df_lat >= -30  ~ "-30 - 0",
        df_lat < -30 & df_lat >= -60 ~ "-60 - -30",
        df_lat < -60 & df_lat >= -90 ~ "-90 - -60",
        TRUE ~ NA),
      # create column that identifies if a species migrates or not
      abs_lat_cent = abs(ja_lat),
      migrant = case_when(
        species %in% migrant_id ~ "Migrant",
        abs_lat_cent > 30      ~ "Non-tropical resident",
        abs_lat_cent <= 30       ~ "Tropical resident"),
      df_lat_bin = case_when(
        species == "Anarhynchus_veredus" & df_lat_bin == "-30 - 0" ~ "30 - 60",
        TRUE ~ df_lat_bin
      ))
toc():beep() # takes a few seconds

# save output
# saveRDS(sp_cent_df,
#         './chapter_1/data/sp_cent_df.rds')
sp_cent_df <- readRDS('./chapter_1/data/sp_cent_df.rds') %>% 
  na.omit()

# jun-aug -----------------------------------------------------------------

# create plot for jun-aug
(ja_species_lat_bin <- ggplot(sp_cent_df,
                          aes(x = factor(ja_lat_bin,
                                            c("-90 - -60",
                                              "-60 - -30",
                                              "-30 - 0",
                                              "0 - 30",
                                              "30 - 60",
                                              "60 - 90")),
                              y = ja_fdist,
                              shape = migrant,
                              color = migrant,
                              fill = migrant)) + 
    geom_boxplot(color = "black",
                 width = .75,
                 size = .5) +
    scale_fill_manual(
      values=c(
        "#fed766",# migrant
        "#fe4a49",# non-tropical res
        "#009fb7" # tropical res
        )) +
    labs(x = "Latitude",
         y = expression(paste("Jun-Aug distinctiveness")),
         title = 'Species-level local distinctiveness') +
    theme_few() +
    theme(legend.position = "none"))


# save output
ggsave(plot = ja_species_lat_bin,
       "./chapter_1/figures/ja_species_lat_bin.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb -----------------------------------------------------------------

# create plot for jun-aug
(df_species_lat_bin <- ggplot(sp_cent_df,
                          aes(x = factor(df_lat_bin,
                                         c("-90 - -60",
                                           "-60 - -30",
                                           "-30 - 0",
                                           "0 - 30",
                                           "30 - 60",
                                           "60 - 90")),
                              y = df_fdist,
                              shape = migrant,
                              color = migrant,
                              fill = migrant)) + 
    geom_boxplot(color = "black",
                 width = .75,
                 size = .5) +
   scale_fill_manual(
     values=c(
       "#fed766",# migrant
       "#fe4a49",# non-tropical res
       "#009fb7" # tropical res
     )) +
   labs(x = "Latitude",
        y = expression(paste("Dec-Feb distinctiveness")),
        title = 'Species-level local distinctiveness') +
   theme_few() +
   theme(legend.position = "none"))

# save output
# save output
ggsave(plot = df_species_lat_bin,
       "./chapter_1/figures/df_species_lat_bin.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)

# global ------------------------------------------------------------------

# create plot for jun-aug
(gl_species_lat_bin_ja <- ggplot(sp_cent_df,
                              aes(x = factor(ja_lat_bin,
                                             c("-90 - -60",
                                               "-60 - -30",
                                               "-30 - 0",
                                               "0",
                                               "0 - 30",
                                               "30 - 60",
                                               "60 - 90")),
                                  y = gl_fdist,
                                  shape = migrant,
                                  color = migrant,
                                  fill = migrant)) + 
   geom_boxplot(color = "black",
                width = .75,
                size = .5) +
   scale_fill_manual(
     values=c(
       "#fed766",# migrant
       "#fe4a49",# non-tropical res
       "#009fb7" # tropical res
     ))  +
   labs(x = "Jun-Aug Latitude",
        y = expression(paste("Global distinctiveness")),
        title = 'Species-level global distinctiveness') +
   theme_few() +
   theme(legend.position = "none"))


# save output
ggsave(plot = gl_species_lat_bin_ja,
       "./chapter_1/figures/gl_species_lat_bin_ja.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)

# dec-feb -----------------------------------------------------------------

# create plot for jun-aug
(gl_species_lat_bin_df <- ggplot(sp_cent_df,
                                 aes(x = factor(df_lat_bin,
                                                c("-90 - -60",
                                                  "-60 - -30",
                                                  "-30 - 0",
                                                  "0",
                                                  "0 - 30",
                                                  "30 - 60",
                                                  "60 - 90")),
                                     y = gl_fdist,
                                     shape = migrant,
                                     color = migrant,
                                     fill = migrant)) + 
   geom_boxplot(color = "black",
                width = .75,
                size = .5) +
   scale_fill_manual(
     values=c(
       "#fed766",# migrant
       "#fe4a49",# non-tropical res
       "#009fb7" # tropical res
     )) +
   labs(x = "Dec-Feb Latitude",
        y = expression(paste("Global distinctiveness")),
        title = 'Species-level global distinctiveness') +
   theme_few() +
   theme(legend.position = "none"))


# save output
ggsave(plot = gl_species_lat_bin_df,
       "./chapter_1/figures/gl_species_lat_bin_df.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# local fdist lat t-tests -------------------------------------------------

# t-test

# jun-aug local 

# nothern hemisphere

# 60 - 90
hi_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "60 - 90")

t.test(ja_fdist ~ migrant, 
       data = hi_nlat, 
       var.equal = FALSE) # no significant differences at this latitude


# 30 - 60
mid_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "30 - 60")

t.test(ja_fdist ~ migrant, 
       data = mid_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# 0 - 30
low_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "0 - 30")

t.test(ja_fdist ~ migrant, 
       data = low_nlat, 
       var.equal = FALSE) # no significant differences at this latitude

# southern hemisphere

# -30 - 0
low_slat <- sp_cent_df %>% 
  filter(ja_lat_bin == "-30 - 0")

t.test(ja_fdist ~ migrant, 
       data = low_slat, 
       var.equal = FALSE) # no significant differences at this latitude

# -60 - -30
mid_slat <- sp_cent_df %>% 
  filter(ja_lat_bin == "-60 - -30")

t.test(ja_fdist ~ migrant, 
       data = mid_slat, 
       var.equal = FALSE) # significant differences at this latitude

# high_slat <- sp_cent_df %>% 
#   filter(ja_lat_bin == "-90 - -30")
# 
# t.test(ja_fdist ~ migrant, 
#        data = high_slat, 
#        var.equal = FALSE) # can't do no res

# dec-feb
# nothern hemisphere

# 60 - 90
hi_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "60 - 90")

t.test(df_fdist ~ migrant, 
       data = hi_nlat, 
       var.equal = FALSE) # no significant differences at this latitude

# 30 - 60
mid_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "30 - 60")

t.test(df_fdist ~ migrant, 
       data = mid_nlat, 
       var.equal = FALSE) # no significant differences at this latitude

# 0 - 30
low_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "0 - 30")

t.test(df_fdist ~ migrant, 
       data = low_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# southern hemisphere

# -30 - 0
low_slat <- sp_cent_df %>% 
  filter(df_lat_bin == "-30 - 0")

t.test(df_fdist ~ migrant, 
       data = low_slat, 
       var.equal = FALSE) # no significant differences at this latitude

# -60 - -30
mid_slat <- sp_cent_df %>% 
  filter(df_lat_bin == "-60 - -30")

t.test(df_fdist ~ migrant, 
       data = mid_slat, 
       var.equal = FALSE) # significant differences at this latitude

# high_slat <- sp_cent_df %>% 
#   filter(df_lat_bin == "-90 - -30")
# 
# t.test(df_fdist ~ migrant, 
#        data = high_slat, 
#        var.equal = FALSE) # can't do no res



# global fdist lat t-tests ------------------------------------------------

# jun-aug global 

# nothern hemisphere

# 60 - 90
hi_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "60 - 90")

t.test(gl_fdist ~ migrant, 
       data = hi_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# 30 - 60
mid_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "30 - 60")

t.test(gl_fdist ~ migrant, 
       data = mid_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# 0 - 30
low_nlat <- sp_cent_df %>% 
  filter(ja_lat_bin == "0 - 30")

t.test(gl_fdist ~ migrant, 
       data = low_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# southern hemisphere

# -30 - 0
low_slat <- sp_cent_df %>% 
  filter(ja_lat_bin == "-30 - 0")

t.test(gl_fdist ~ migrant, 
       data = low_slat, 
       var.equal = FALSE) # significant differences at this latitude

# -60 - -30
mid_slat <- sp_cent_df %>% 
  filter(ja_lat_bin == "-60 - -30")

t.test(gl_fdist ~ migrant, 
       data = mid_slat, 
       var.equal = FALSE) # significant differences at this latitude

# dec-feb
# nothern hemisphere

# 60 - 90
hi_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "60 - 90")

t.test(gl_fdist ~ migrant, 
       data = hi_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# 30 - 60
mid_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "30 - 60")

t.test(gl_fdist ~ migrant, 
       data = mid_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# 0 - 30
low_nlat <- sp_cent_df %>% 
  filter(df_lat_bin == "0 - 30")

t.test(gl_fdist ~ migrant, 
       data = low_nlat, 
       var.equal = FALSE) # significant differences at this latitude

# southern hemisphere

# -30 - 0
low_slat <- sp_cent_df %>% 
  filter(df_lat_bin == "-30 - 0")

t.test(gl_fdist ~ migrant, 
       data = low_slat, 
       var.equal = FALSE) # significant differences at this latitude

# -60 - -30
mid_slat <- sp_cent_df %>% 
  filter(df_lat_bin == "-60 - -30")

t.test(gl_fdist ~ migrant, 
       data = mid_slat, 
       var.equal = FALSE) # significant differences at this latitude

# high_slat <- sp_cent_df %>% 
#   filter(df_lat_bin == "-90 - -30")
# 
# t.test(gl_fdist ~ migrant, 
#        data = high_slat, 
#        var.equal = FALSE) # can't do no res








# residents lat id --------------------------------------------------------

test <- sp_cent_df %>% 
  mutate(
    abs_lat_cent = abs(ja_lat),
    migrant = case_when(
    species %in% migrant_id ~ "migrant",
    abs_lat_cent >= 60  ~ "high-latitude resident",
    abs_lat_cent >= -30 & abs_lat_cent < 30  ~ "tropical resident",
    TRUE ~ "mid-latitude resident"
  ))

# birds above n = 2. they are Loxia_pytyopsittacus and Poecile_cinctus
