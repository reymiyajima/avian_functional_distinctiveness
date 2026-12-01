# script for null models

# libraries ---------------------------------------------------------------

# data manipulation
library(dplyr)
library(tidyr)
library(purrr)
library(SESraster)
library(reshape2)
library(tibble)

# geospatial
library(terra)
library(tidyterra)
library(sf)
library(tmap)

# visualization
library(ggplot2)
library(ggpubr)
library(paletteer)

# misc
library(janitor)
library(tictoc)
library(beepr)
library(ggplot2)
library(funrar)

set.seed(4)

# data --------------------------------------------------------------------
# geospatial

# rasters containing the presence absence values
ja_period_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif")

df_period_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif")

# shape file for the zoogeographic regions
zoobio_reg_sf <- st_read("./chapter_1/data/CMEC_regions_realms/newRealms.shp")

# local distinctiveness values
fdist_ja_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds")
fdist_df_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds")

ja_fdist_rast <- ja_period_rast
values(ja_fdist_rast) <- fdist_ja_values

df_fdist_rast <- df_period_rast
values(df_fdist_rast) <- fdist_df_values

#rasters containing the global distinctiveness values
fdist_ja_values_global <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_global_vals.rds")
ja_global_distinctiveness_rast <- ja_period_rast
values(ja_global_distinctiveness_rast) <- fdist_ja_values_global

fdist_df_values_global <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_global_vals.rds")
df_global_distinctiveness_rast <- df_period_rast
values(df_global_distinctiveness_rast) <- fdist_df_values_global

# species global distinctiveness values
global_distinctiveness <- read.csv("./chapter_1/data/functional_distinctiveness_values/global_distinctiveness_values.csv")

#gowers distance matrix
gow_dist_mat <- readRDS("./chapter_1/data/gowers_distance/gowers_distance_final_df.rds") %>% 
  as.matrix() 

# for masking oceans
world <- data('World')

# coordinates
latlon <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")%>% 
  select(longitude,
         latitude)

# correlation tests -------------------------------------------------------

# measure correlation and direction between FDist and species richness

# obtain species richness values
ja_sr_values <- values(app(terra::mask(ja_period_rast, 
                     World),
                sum,
                na.rm = TRUE)) %>% 
  as.numeric()

df_sr_values <- values(app(terra::mask(df_period_rast, 
                        World),
                   sum,
                   na.rm = TRUE)) %>% 
  as.numeric()

# assemblage-level local fdist values
ja_fdist_local_values <- values(app(terra::mask(ja_fdist_rast,World),
                                   mean, 
                                   na.rm = TRUE)) %>% 
  as.numeric()

df_fdist_local_values <- values(app(terra::mask(df_fdist_rast,World),
                                          mean, 
                                          na.rm = TRUE)) %>% 
  as.numeric()

# assemblage-level global fdist values
ja_fdist_global_values <- values(app(terra::mask(ja_global_distinctiveness_rast,
                                             World),
                                       mean, 
                                       na.rm = TRUE)) %>% 
  as.numeric()

df_fdist_global_values <- values(app(terra::mask(df_global_distinctiveness_rast,
                                                World),
                                          mean, 
                                          na.rm = TRUE)) %>% 
  as.numeric()

# store values into a single dataframe

assemblage_values <- data.frame(ja_local = ja_fdist_local_values,
                                df_local = df_fdist_local_values,
                                ja_global = ja_fdist_global_values,
                                df_global = df_fdist_global_values,
                                ja_sr = ja_sr_values,
                                df_sr = df_sr_values)

# calculate FDist and species richness correlations

# local
cor.test(assemblage_values$ja_local,
         assemblage_values$ja_sr,
         method = 'spearman',
         exact= FALSE) # rho = -0.3073113,  p-value < 2.2e-16

cor.test(assemblage_values$df_local,
         assemblage_values$df_sr,
         method = 'spearman',
         exact= FALSE) # -0.4150536, p-value < 2.2e-16

# global
cor.test(assemblage_values$ja_global,
         assemblage_values$ja_sr,
         method = 'spearman',
         exact= FALSE) # rho = -0.8222517,  p-value < 2.2e-16

cor.test(assemblage_values$df_global,
         assemblage_values$df_sr,
         method = 'spearman',
         exact= FALSE) # -0.8676275, p-value < 2.2e-16

# plot relationships
(ja_local_sr_plot <- ggplot(assemblage_values,
                         aes(x = ja_sr,
                             y = ja_local)) +
    geom_point(alpha = .4) +
    labs(x = "Jun-Aug Species Richness",
         y = expression(paste("Jun-Aug assemblage-level local distinctiveness"))) +
    theme_bw())

(df_local_sr_plot <- ggplot(assemblage_values,
                               aes(x = df_sr,
                                   y = df_local)) +
    geom_point(alpha = .4) +
    labs(x = "Dec-Feb Species Richness",
         y = expression(paste("Dec-Feb assemblage-level local distinctiveness")))+
    theme_bw())

(ja_global_sr_plot <- ggplot(assemblage_values,
                               aes(x = ja_sr,
                                   y = ja_global)) +
    geom_point(alpha = .4) +
    labs(x = "Jun-Aug Species Richness",
         y = expression(paste("Jun-Aug assemblage-level global distinctiveness")))+
    theme_bw())

(df_global_sr_plot <- ggplot(assemblage_values,
                                  aes(x = df_sr,
                                      y = df_global)) +
    geom_point(alpha = .4) +
    labs(x = "Dec-Feb Species Richness",
         y = expression(paste("Dec-Feb assemblage-level global distinctiveness"))) +
    theme_bw())

(sr_cor_plot <- ggarrange(ja_local_sr_plot,
                          ja_global_sr_plot,
                          df_local_sr_plot,
                          df_global_sr_plot))

ggsave(plot = sr_cor_plot,
       "./chapter_1/figures/sr_cor_plot.pdf",
       width = 8,
       height = 8)

# species pools -----------------------------------------------------------

#create the species pools for that will be used for null model randomization

#create a vector object
zoobio_reg_vect <- zoobio_reg_sf %>%
  vect() 

#Identify species in each zoogeographic region for each season The first column of the dataframe identifies the zoogeographic region 

tic()
ja_pools <- terra::extract(ja_period_rast, zoobio_reg_vect) %>%
  pivot_longer(!ID,names_to = "species", values_to = 'count') %>% 
  mutate(count = replace(count,is.na(count),0)) %>% 
  pivot_wider(names_from = ID,  
              id_cols = species,
              values_fn = sum,
              values_from = count,
              names_prefix = "region_") %>% 
  rename(Neotropical = region_1,
         Australian = region_2,
         Afrotropical = region_3,
         Madagascan = region_4,
         Oceanina = region_5,
         Oriental = region_6,
         Panamanian = region_7,
         'Saharo-Arabian' = region_8,
         Nearctic = region_9,
         'Sino-Japanese' = region_10, 
         Palearctic = region_11) %>% 
  clean_names()
toc()
beep() # takes ~40 seconds

tic()
df_pools <- terra::extract(df_period_rast, zoobio_reg_vect) %>%
  pivot_longer(!ID,names_to = "species", values_to = 'count') %>% 
  mutate(count = replace(count,is.na(count),0)) %>% 
  pivot_wider(names_from = ID,  
              id_cols = species,
              values_fn = sum,
              values_from = count,
              names_prefix = "region_") %>% 
  rename(Neotropical = region_1,
         Australian = region_2,
         Afrotropical = region_3,
         Madagascan = region_4,
         Oceanina = region_5,
         Oriental = region_6,
         Panamanian = region_7,
         'Saharo-Arabian' = region_8,
         Nearctic = region_9,
         'Sino-Japanese' = region_10, 
         Palearctic = region_11) %>% 
  clean_names()
beep()
toc() # takes ~40 seconds

# create lists for each region
ja_pools_list <- list() # initialize an empty list to store results
df_pools_list <- list() 

# # list of the regions
zoogeo_region <- ja_pools %>%
  select(!species) %>%
  colnames()

# use map to filter species for each region
ja_pools_list <- ja_pools %>%
  select(-species) %>%  
  purrr::map(~ ja_pools$species[.x > 0]) # filter names where values are greater than zero

# do this for dec-feb
df_pools_list <- df_pools %>%
  select(-species) %>%  
  purrr::map(~ df_pools$species[.x > 0]) 

#extract species names
names <- names(ja_period_rast)
length(names) #10321 species

# Identify names in a zoogeographic realm
unique_names_ja <- unique(unlist(ja_pools_list))
length(unique_names_ja) #9697 are in a realm

unique_names_df <- unique(unlist(df_pools_list))
length(unique_names_df) #9701 are in a realm

# list of names not in a realm
realmless_sp_ja <- setdiff(names,unique_names_ja) 
length(realmless_sp_ja) #624 are not in a realm in the breeding season

realmless_sp_df <- setdiff(names,unique_names_df)  
length(realmless_sp_df) #620 are not in a realm in the nonbreeding season

realmless_sp <- unique(c(realmless_sp_ja,realmless_sp_df)) 
length(realmless_sp) # For both periods there is a total of 626 species are not placed in a realm

# calculate the centroid of each zoogeographic realm
realm_centroids <- zoobio_reg_sf %>% 
  vect() %>% 
  centroids(inside = TRUE)

# plot the polygons and centroids
ggplot(zoobio_reg_sf) +
  geom_sf() +
  geom_sf(data = realm_centroids) +
  theme_minimal()

# identify species not in a realm then convert rasters to vector objects and identify centroid of each species' polygon

# get lat and long coordinates
longlat <- ja_period_rast[[1]] %>% 
  as.data.frame(xy = TRUE) %>% 
  dplyr::select(x,y) %>% 
  dplyr::rename(long = x,
                lat = y)

#identify the realmless species for the breeding season
realmless_sp_ja_rast <- subset(ja_period_rast,
                               realmless_sp) %>% 
  as.data.frame() %>% 
  mutate_if(is.numeric, ~1 * (. > 0)) %>% 
  cbind(longlat) %>% 
  as_spatraster(xycols = 627:628, crs = 'EPSG:4326')

# plot check
# plot(realmless_sp_ja_rast[[1:5]])


# identify the realmless species for dec-feb
realmless_sp_df_rast <- subset(df_period_rast,
                                  realmless_sp) %>% 
  as.data.frame() %>% 
  mutate_if(is.numeric, ~1 * (. > 0)) %>% 
  cbind(longlat) %>% 
  as_spatraster(xycols = 627:628, crs = 'EPSG:4326')


# the error is calculating the species centroid
# loop through species and calculate their range centroid

tic()
sp_ja_centroid <- list()
for (i in 1:length(realmless_sp)) {
  
  sp_ja_centroid[[i]] <- colMeans(xyFromCell(realmless_sp_ja_rast[[i]],
                                          which(realmless_sp_ja_rast[[i]][]==1))) 
  }

sp_df_centroid <- list()
for (j in 1:length(realmless_sp)) {
  sp_df_centroid[[j]] <- colMeans(xyFromCell(realmless_sp_df_rast[[j]],
                                              which(realmless_sp_df_rast[[j]][]==1)))
  }
toc() # takes ~10 seconds

# add names
names(sp_ja_centroid) <- realmless_sp
names(sp_df_centroid) <- realmless_sp

# create a dataframe with each species centroid for jun-aug
sp_ja_centroid_df <- as.data.frame(sp_ja_centroid)

# pull lat and long coordinates 
ja_cent_long <- sp_ja_centroid_df[1,] %>% 
  melt() %>% 
  pull(value)
ja_cent_lat <- sp_ja_centroid_df[2,] %>% 
  melt() %>% 
  pull(value)

#create a dataframe with each species centroid for dec-feb
sp_df_centroid_df <- as.data.frame(sp_df_centroid)

# pull lat and long coordinates 
df_cent_long <- sp_df_centroid_df[1,] %>% 
  melt() %>% 
  pull(value)
df_cent_lat <- sp_df_centroid_df[2,] %>% 
  melt() %>% 
  pull(value)

# turn dataframe into a spatvector object, jun-aug
ja_cent_longlat <- bind_cols(realmless_sp,
                          ja_cent_long,
                          ja_cent_lat) %>% 
  dplyr::rename(species = '...1',
                long = '...2',
                lat = '...3') 

# do this for dec-feb
df_cent_longlat <- bind_cols(realmless_sp,
                             df_cent_long,
                             df_cent_lat) %>% 
  dplyr::rename(species = '...1',
                long = '...2',
                lat = '...3') 

# get find nans species 
ja_nans <- ja_cent_longlat %>% 
  dplyr::filter(is.nan(long))

nan_sp <- df_cent_longlat %>% 
  dplyr::filter(is.nan(long)) %>% 
  rbind(ja_nans) %>% 
  dplyr::pull(species)

# update nans species for jun-aug
ja_sp_nan <- ja_cent_longlat %>% 
  dplyr::filter(species %in% nan_sp) %>% 
  dplyr::filter(species != 'Chaetura_meridionalis')

# update nans species for dec-feb
df_sp_nan <- df_cent_longlat %>% 
  dplyr::filter(species %in% nan_sp) %>% 
  dplyr::filter(species == 'Chaetura_meridionalis')

sp_nan_update <- ja_sp_nan %>% 
  rbind(df_sp_nan)

# get lat long coordinates for centroids for jun-aug and dec-feb
ja_cent_longlatII <- ja_cent_longlat %>% 
  rows_update(sp_nan_update) %>% 
  na.omit() %>% 
  st_as_sf(coords = c('long','lat')) %>% 
  vect()

df_cent_longlatII <- df_cent_longlat %>% 
  rows_update(sp_nan_update)%>% 
  na.omit() %>% 
  st_as_sf(coords = c('long','lat')) %>% 
  vect()

# add coordinate reference system
crs(ja_cent_longlatII) <- 'EPSG:4326'
crs(df_cent_longlatII) <- 'EPSG:4326'

ja_realmless_sp_names <- ja_cent_longlatII$species
df_realmless_sp_names <- df_cent_longlatII$species
realms <- realm_centroids$Realm

# calculate the distance between a species centroid and each realm's centroid
ja_realm_sp_dist <- distance(realm_centroids,
                             ja_cent_longlatII) 
rownames(ja_realm_sp_dist) <- realms
colnames(ja_realm_sp_dist) <- ja_realmless_sp_names

df_realm_sp_dist <- distance(realm_centroids,
                             df_cent_longlatII) 
rownames(df_realm_sp_dist) <- realms
colnames(df_realm_sp_dist) <- df_realmless_sp_names

# transpose to be in long-data format
ja_realm_sp_dist <- t(ja_realm_sp_dist)
df_realm_sp_dist <- t(df_realm_sp_dist)

# identify which realm each species belongs to
ja_realm_sp_ID <- t(apply(ja_realm_sp_dist, 
                          1, 
                          function(x) {
  # find the minimum value in the row
  min_value <- min(x)
  # replace the minimum value with 1
  x[x == min_value] <- 1
  # Replace all other values with 0
  x[x != 1] <- 0
  return(x)
})) %>% 
  as.data.frame()

ja_realm_sp_ID$realm <- apply(ja_realm_sp_ID, 
                              1,
                              function(x) names(x)[which.max(x)])

# add species column
ja_realm_sp_ID <- ja_realm_sp_ID %>% 
  rownames_to_column('species')

# repeat for dec-feb
df_realm_sp_ID <- t(apply(df_realm_sp_dist,
                          1, 
                          function(x) {
  # find the minimum value in the row
  min_value <- min(x)
  # replace the minimum value with 1
  x[x == min_value] <- 1
  # replace all other values with 0
  x[x != 1] <- 0
  return(x)
})) %>% 
  as.data.frame()

df_realm_sp_ID$realm <- apply(df_realm_sp_ID,
                              1,
                              function(x) names(x)[which.max(x)])

# add species column
df_realm_sp_ID <- df_realm_sp_ID %>% 
  rownames_to_column('species')

# group by realm

# jun-aug
ja_realm_sp_ID_group <- ja_realm_sp_ID %>% 
  select(species,
         realm) %>% 
  dplyr::group_by(realm) %>% 
  mutate(n = 1:n()) %>% 
  spread(realm, species) %>% 
  select(-n) 

# dec-feb
df_realm_sp_ID_group <- df_realm_sp_ID %>% 
  select(species,
         realm) %>% 
  dplyr::group_by(realm) %>% 
  mutate(n = 1:n()) %>% 
  spread(realm, species) %>% 
  select(-n) 

# put species name in the correct order

# jun-aug
ja_pools_list_ordered <- ja_pools_list[order(names(ja_pools_list))]

ja_pools_list_updated <- ja_pools_list_ordered

# dec-feb
df_pools_list_ordered <- df_pools_list[order(names(df_pools_list))]

df_pools_list_updated <- df_pools_list_ordered

# add realm_sp_ID to list
for (i in 1:ncol(ja_realm_sp_ID_group)) {
  
  ja_pools_list_updated[[i]] <-  c(ja_pools_list_ordered[[i]],
                                         ja_realm_sp_ID_group[,i] %>% 
                                           dplyr::pull() %>% 
                                           na.omit())

}

# add realm_sp_ID to list
for (i in 1:ncol(df_realm_sp_ID_group)) {
  
  df_pools_list_updated[[i]] <-  c(df_pools_list_ordered[[i]],
                                         df_realm_sp_ID_group[,i] %>% 
                                           dplyr::pull() %>% 
                                           na.omit())
  
}


# antarctica pool
antarctica <- World %>% 
  filter(continent == "Antarctica") %>% 
  vect()

# pool during jun-aug
ant_ja_pool <- terra::extract(ja_period_rast, 
                              antarctica) %>%
  pivot_longer(!ID,names_to = "species", 
               values_to = 'count') %>% 
  mutate(count = replace(count,
                         is.na(count),
                         0)) %>% 
  filter(count == 1) %>% 
  pull(species)

# pool during dec-feb
ant_df_pool <- terra::extract(df_period_rast, 
                              antarctica) %>%
  pivot_longer(!ID,names_to = "species", 
               values_to = 'count') %>% 
  mutate(count = replace(count,
                         is.na(count),
                         0)) %>% 
  filter(count == 1) %>% 
  pull(species)

# add antarctic species to the species pool list
# jun-aug
names <- names(ja_pools_list_updated)
ja_pools_list_updated <- c(ja_pools_list_updated,
                           list(ant_ja_pool))

names(ja_pools_list_updated) <- c(names,
                                  "antarctica")
length(unique(unlist(ja_pools_list_updated))) # 10321 sp

# dec-feb
names <- names(df_pools_list_updated)
df_pools_list_updated <- c(df_pools_list_updated,
                           list(ant_df_pool))

names(df_pools_list_updated) <- c(names,
                                  "antarctica")
length(unique(unlist(df_pools_list_updated))) # 10321 sp

# save and read in lists --------------------------------------------------

#save ja_pools_list_updated
# saveRDS(ja_pools_list_updated, './chapter_1/data/ja_pools_list_updated.rds')

# read in
ja_pools_list_updated <- readRDS('./chapter_1/data/ja_pools_list_updated.rds')

# save df_pools_list_updated
# saveRDS(df_pools_list_updated, './chapter_1/data/df_pools_list_updated.rds')

# read in
df_pools_list_updated <- readRDS('./chapter_1/data/df_pools_list_updated.rds')


# antarctica spatvect
antarctica <- World %>% 
  filter(continent == "Antarctica") %>% 
  vect()


# jun-aug rast randomize --------------------------------------------------

# randomize the presence absent rasters for jun-aug

# make zoobio_reg_sf in the same order as the regional pool lists
zoobio_reg_sf <- arrange(zoobio_reg_sf, Realm)

# create a model raster with 12 layers
realm_rast <- ja_period_rast[[1:12]]

# loop through the first 11 realms and turn them into rasters
for (i in 1:11) {
  
  realm_i <- zoobio_reg_sf[i,] %>%
    vect() # turn into a spatvect
  
  realm_rast[[i]] <- rasterize(realm_i,
                               ja_period_rast[[1]]) # get realm spatrasters
}

# rasterize antarctica 
ant_rast <- rasterize(antarctica,
                      ja_period_rast[[1]])
# plot(ant_rast)

# add antarctica to raster stack
realm_rast[[12]] <- ant_rast

plot(realm_rast)

# find species multiple realms
species <- unlist(ja_pools_list_updated)
in_multi_realm <- unique(species[duplicated(species)]) # 3468 of them

tic()
for (i in 1:100) { # repeats this 100 times
  
  realm_list <- list()
  
  # tic()
  for (j in 1:12) { # randomize species presence in each realm
    realm_list[[j]] <- bootspat_naive(terra::mask(ja_period_rast[[ja_pools_list_updated[[j]]]],
                                           realm_rast[[j]]),
                                      random = "site") %>% 
      values()
  }
  # toc();beep() # one cycle of this loop takes ~4 min
  
  # get sitexsp
  null_sxsp_mat <- do.call(cbind,realm_list)
  
  null_sxsp_df <- null_sxsp_mat %>% 
    as.data.frame() %>% 
    select(all_of(unique(species)))
  
  tic()
  for (k in 1:length(in_multi_realm)) { 
    # find species
    sp_k <- null_sxsp_mat[,grepl(in_multi_realm[[k]],colnames(null_sxsp_mat))]
    # convert na/nans to zeros
    sp_k[is.na(sp_k)] <- 0
    # take row sum 
    sp_k <- rowSums(sp_k) 
    # store in list
    null_sxsp_df[,in_multi_realm[[k]]] <- sp_k
    
  }
  # toc();beep() # takes 27 sec
  
  # convert na/nans to zeros
  null_sxsp_df[is.na(null_sxsp_df)] <- 0
  # ensure that null matrix is binary
  null_sxsp_df[null_sxsp_df > 1] <- 1
  
  # save the output
  saveRDS(null_sxsp_df,
          file=paste0("./chapter_1/data/null_assemblages/local_null/jun_aug/null_ja_sxsp_",i,".rds"))

}
toc();beep() # takes ~8 hours


# dec-feb rast randomize --------------------------------------------------

# randomize the presence absent rasters for dec-feb

# make zoobio_reg_sf in the same order as the regional pool lists
zoobio_reg_sf <- arrange(zoobio_reg_sf, Realm)

# create a model raster with 12 layers
realm_rast <- df_period_rast[[1:12]]

# loop through the first 11 realms and turn them into rasters
for (i in 1:11) {
  
  realm_i <- zoobio_reg_sf[i,] %>%
    vect() # turn into a spatvect
  
  realm_rast[[i]] <- rasterize(realm_i,
                               df_period_rast[[1]]) # get realm spatrasters
}

# rasterize antarctica spatvect
ant_rast <- rasterize(antarctica,
                      df_period_rast[[1]])
# plot(ant_rast)

# add realm rast stack
realm_rast[[12]] <- ant_rast
# plot(realm_rast)

# find species multiple realms
species <- unlist(df_pools_list_updated)
in_multi_realm <- unique(species[duplicated(species)]) # 3519 of them

tic()
for (i in 1:100) { # repeats this 100 times
  
  realm_list <- list()
  
  for (j in 1:12) { # randomize species presence in each realm
    realm_list[[j]] <- bootspat_naive(mask(df_period_rast[[df_pools_list_updated[[j]]]],
                                           realm_rast[[j]]),
                                      random = "site") %>% 
      values()
  }
  
  # get site x species matrix
  null_sxsp_mat <- do.call(cbind,realm_list)
  
  null_sxsp_df <- null_sxsp_mat %>% 
    as.data.frame() %>% 
    select(all_of(unique(species)))
  
  for (k in 1:length(in_multi_realm)) { 
    # find species
    sp_k <- null_sxsp_mat[,grepl(in_multi_realm[[k]],colnames(null_sxsp_mat))]
    # convert na/nans to zeros
    sp_k[is.na(sp_k)] <- 0
    # take row sum 
    sp_k <- rowSums(sp_k) 
    # store in list
    null_sxsp_df[,in_multi_realm[[k]]] <- sp_k
    
  }
  
  # convert na/nans to zeros
  null_sxsp_df[is.na(null_sxsp_df)] <- 0
  # ensure that null matrix is binary
  null_sxsp_df[null_sxsp_df > 1] <- 1
  
  # save the output
  saveRDS(null_sxsp_df,
          file=paste0("./chapter_1/data/null_assemblages/local_null/dec_feb/null_df_sxsp_",i,".rds"))
  
}
toc();beep()  # takes 6 hours

# global fdist jun-aug randomize ------------------------------------------

# use the randomized jun-aug presence absent and replace the presence value with species global fdist value

tic()
for (i in 1:100) {
  # load in null assemblages for breeding season
  null_assem <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/jun_aug/null_ja_sxsp_",i,".rds"))
  
  for (j in 1:nrow(global_distinctiveness)) {
  
  # get name order for null assemblages
  null_name_ord <- colnames(null_assem)
  
  # change global distinct order to match the null assemblages
  glob_dist <- global_distinctiveness[match(null_name_ord,global_distinctiveness$species),]
    
  # replace presence values with global distinct values
  null_assem[,j] <- ifelse(null_assem[,j] == 1, glob_dist$global_distinctiveness[[j]], null_assem[,j])
  
  }
  
  # change zeros to Nas
  null_assem[null_assem == 0] <- NA
  
  # save result
  saveRDS(null_assem,
          file=paste0("./chapter_1/data/null_assemblages/global_null/jun_aug/null_ja_global_",i,".rds"))
  
}
toc();beep() # takes ~2 hrs


# global fdist dec-feb randomize ------------------------------------------

# use the randomized dec-feb presence absent and replace the presence value with species global fdist value


tic()
for (i in 1:100) {
  # load in null assemblages for breeding season
  null_assem <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/dec_feb/null_df_sxsp_",i,".rds"))
  
  for (j in 1:nrow(global_distinctiveness)) {
    
    # get name order for null assemblages
    null_name_ord <- colnames(null_assem)
    
    # change global distinct order to match the null assemblages
    glob_dist <- global_distinctiveness[match(null_name_ord,global_distinctiveness$species),]
    
    # replace presence values with global distinct values
    null_assem[,j] <- ifelse(null_assem[,j] == 1, glob_dist$global_distinctiveness[[j]], null_assem[,j])
    
  }
  
  # change zeros to Nas
  null_assem[null_assem == 0] <- NA
  
  # save result
  saveRDS(null_assem,
          file=paste0("./chapter_1/data/null_assemblages/global_null/dec_feb/null_df_global_",i,".rds"))
  
}
toc();beep() # takes ~2 hrs

# calculate null local jun-aug fdist --------------------------------------

# calculate assemblage-level fdist using new randomized jun-aug rasters

#Chunks to iterate over
mat_chunks_df <- data.frame(from = seq(from = 1, to = 64800, by = 6480),
                            to = seq(from = 6480, to = 64800, by = 6480))

tic()
for (i in 1:100) { # outer loop repeats this 100 times
  
  # load in null assemblages for jun-aug 
  null_assem <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/jun_aug/null_ja_sxsp_",i,".rds"))
  
  # create a list to store results in
  null_ja_fd_ls <- list()
  
  # loop to cut up matrix chunks and calculate distinctiveness for each matrix chunk
  for(j in 1:nrow(mat_chunks_df)){ # inner loop calculates local fdist
    
    # pulling out a matrix chunk
    null_ja_fd_ls[[j]] <- null_assem[mat_chunks_df[j,]$from:mat_chunks_df[j,]$to,] %>%
      # calculating species local functional distinctiveness
      distinctiveness(., gow_dist_mat) %>%
      # calculating the null assemblage functional distinctiveness of all the species in a given grid cell
      rowMeans(na.rm = TRUE) %>%
      #Converting it to a matrix for the rbind call
      as.matrix()
  }
  
  # binding all the matrix chunks in the list into a single matrix
  null_ja_fd_values <- do.call("rbind", 
                               null_ja_fd_ls)
  
  # overwriting raster values to map functional distinctiveness onto the world
  null_ja_fd_values[is.nan(null_ja_fd_values),] <- NA
  
  saveRDS(null_ja_fd_values,
          file=paste0("./chapter_1/data/null_assemblages/local_null/null_lcl_fdist_ja/null_lcl_fdist_ja_",i,".rds"))
  
}
toc();beep() 


# calculate null local dec-feb fdist --------------------------------------

# calculate assemblage-level fdist using new randomized dec-feb rasters

tic()
for (i in 1:100) { # outer loop repeats this 100 times
  
  # load in null assemblages for dec-feb
  null_assem <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/dec_feb/null_df_sxsp_",i,".rds"))
  
  # create a list to store results in
  null_df_fd_ls <- list()
  
  # loop to cut up matrix chunks and calculate distinctiveness for each matrix chunk
  for(j in 1:nrow(mat_chunks_df)){ # inner loop calculates local fdist
    
    # pulling out a matrix chunk
    null_df_fd_ls[[j]] <- null_assem[mat_chunks_df[j,]$from:mat_chunks_df[j,]$to,] %>%
      # calculating species local functional distinctiveness
      distinctiveness(., gow_dist_mat) %>%
      # calculating the null assemblage functional distinctiveness of all the species in a given grid cell
      rowMeans(na.rm = TRUE) %>%
      #Converting it to a matrix for the rbind call
      as.matrix()
  }
  
  # binding all the matrix chunks in the list into a single matrix
  null_df_fd_values <- do.call("rbind", 
                               null_df_fd_ls)
  
  # overwriting raster values to map functional distinctiveness onto the world
  null_df_fd_values[is.nan(null_df_fd_values),] <- NA
  
  saveRDS(null_df_fd_values,
          file=paste0("./chapter_1/data/null_assemblages/local_null/null_lcl_fdist_df/null_lcl_fdist_df_",i,".rds"))
  
}
toc();beep() 


# jun-aug local ses -------------------------------------------------------

# get null assemblages values for each of the 100 randomized assemblages

# create list to store null assemblages in
ja_null_mean <- list()

for (i in 1:100){  # pull out null assemblages and store in a list
 
  ja_null_mean[[i]] <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/null_lcl_fdist_ja/null_lcl_fdist_ja_",i,".rds"))

}

# turn list into a matrix
local_ja_null <- do.call(cbind, 
                         ja_null_mean)

# save output
# saveRDS(local_ja_null,
#         file = "./chapter_1/data/null_assemblages/local_null/local_ja_null_values.rds")

# read in data
local_ja_null <- readRDS("./chapter_1/data/null_assemblages/local_null/local_ja_null_values.rds")


# take the mean of the nulls
ja_null_mean <- apply(local_ja_null,1,mean,na.rm=TRUE)

# take the sd of the nulls
ja_null_sd <- apply(local_ja_null,1,sd,na.rm=TRUE)

# extract observed raw values
ja_obs <- apply(fdist_ja_values,1, mean, na.rm = TRUE) 

# create a matrix with the latitude position for each value
ja_ses <- latlon %>% 
  cbind(ja_obs,
        ja_null_mean,
        ja_null_sd)

# calculate SES
ja_ses$local_ses <- NA
for (i in 1:nrow(ja_ses)){
  # ses = (obs - mean(null))/(sd(null))
  ja_ses[i,6] <- (ja_ses[i,3] - ja_ses[i,4])/ja_ses[i,5]
}

# plot check
ja_ses_rast_local <- ja_ses %>% 
  select(longitude,latitude,local_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(ja_ses_rast_local)



# dec-feb local ses -------------------------------------------------------


# get null assemblages values for each of the 100 randomized assemblages

# create list to store null assemblages in
df_null_mean <- list()

for (i in 1:100){ # pull out null assemblages one by one
  
  df_null_mean[[i]] <- readRDS(file=paste0("./chapter_1/data/null_assemblages/local_null/null_lcl_fdist_df/null_lcl_fdist_df_",i,".rds")) 
  
}

# turn list into a matrix
local_df_null <- do.call(cbind, 
                         df_null_mean)

# save output
# saveRDS(local_df_null,
#         file = "./chapter_1/data/null_assemblages/local_null/local_df_null_values.rds")

local_df_null <- readRDS(file = "./chapter_1/data/null_assemblages/local_null/local_df_null_values.rds")

# take the mean of the nulls
df_null_mean <- apply(local_df_null,1,mean,na.rm=TRUE)

# take the sd of the nulls
df_null_sd <- apply(local_df_null,1,sd,na.rm=TRUE)

# extract observed raw values
df_obs <- apply(fdist_df_values,1, mean, na.rm = TRUE) 

# create a matrix with the latitude position for each value
df_ses <- latlon %>% 
  cbind(df_obs,
        df_null_mean,
        df_null_sd)

# calculate SES
df_ses$local_ses <- NA
for (i in 1:nrow(df_ses)){
  # ses = (obs - mean(null))/(sd(null))
  df_ses[i,6] <- (df_ses[i,3] - df_ses[i,4])/df_ses[i,5]
}

# plot check
df_ses_rast_local <- df_ses %>% 
  select(longitude,latitude,local_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(df_ses_rast_local)


# jun-aug global ses ------------------------------------------------------

# get null assemblages values for each of the 100 randomized assemblages

# create list to store null assemblages in
ja_null_global <- list()

tic()
for (i in 1:100){
  
  # pull out null assemblages one by one
 null_i <- readRDS(file=paste0("./chapter_1/data/null_assemblages/global_null/jun_aug/null_ja_global_",i,".rds")) %>%
   # take the average of each grid cell
   as.matrix()
 
 # store in list
 ja_null_global[[i]] <- apply(null_i,1,mean,na.rm = TRUE)
 
}
toc();beep() # takes ~45 min

# turn list into a matrix
global_ja_null <- do.call(cbind, ja_null_mean)

# saveRDS(global_breed_null,
#         file = "./chapter_1/data/null_assemblages/global_null/global_ja_null_values.rds")

global_ja_null <- readRDS(file = "./chapter_1/data/null_assemblages/global_null/global_ja_null_values.rds")

# take the mean of the nulls
global_ja_null_mean <- apply(global_ja_null,1,mean,na.rm=TRUE)

# take the sd of the nulls
global_ja_null_sd <- apply(global_ja_null,1,sd,na.rm=TRUE)

# extract observed raw values
global_ja_obs <- apply(fdist_ja_values_global,1, mean, na.rm = TRUE) 

# create a matrix with the latitude position for each value
global_ja_ses <- latlon %>% 
  cbind(global_ja_obs,
        global_ja_null_mean,
        global_ja_null_sd)

# calculate SES
global_ja_ses$global_ses <- NA
for (i in 1:nrow(global_ja_ses)){
  # ses = (obs - mean(null))/(sd(null))
  global_ja_ses[i,6] <- (global_ja_ses[i,3] - global_ja_ses[i,4])/global_ja_ses[i,5]
}

# plot check
global_ja_ses_rast <- global_ja_ses %>% 
  select(longitude,latitude,global_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(global_ja_ses_rast)


# dec-feb global ses ------------------------------------------------------


# get null assemblages values for each of the 100 randomized assemblages

# create list to store null assemblages in
df_null_global <- list()

tic()
for (i in 1:100){
  # pull out null assemblages one by one
  null_i <- readRDS(file=paste0("./chapter_1/data/null_assemblages/global_null/dec_feb/null_df_global_",i,".rds")) %>% 
    # take the average of each grid cell
    as.matrix()
  
  # store in list
  df_null_global[[i]] <- apply(null_i,1,mean,na.rm = TRUE)
  
}
toc();beep() # takes ~45 min

# turn list into a matrix
global_df_null <- do.call(cbind, df_null_mean)

# save output
# saveRDS(global_nonbreed_null,
#         file = "./chapter_1/data/null_assemblages/global_null/global_df_null_values.rds")

global_df_null <- readRDS("./chapter_1/data/null_assemblages/global_null/global_df_null_values.rds")

# take the mean of the nulls
global_df_null_mean <- apply(global_df_null,1,mean,na.rm=TRUE)

# take the sd of the nulls
global_df_null_sd <- apply(global_df_null,1,sd,na.rm=TRUE)

# extract observed raw values
global_df_obs <- apply(fdist_df_values_global,1, mean, na.rm = TRUE) 

# create a matrix with the latitude position for each value
global_df_ses <- latlon %>% 
  cbind(global_df_obs,
        global_df_null_mean,
        global_df_null_sd)

# calculate SES
global_df_ses$global_ses <- NA
for (i in 1:nrow(global_df_ses)){
  # ses = (obs - mean(null))/(sd(null))
  global_df_ses[i,6] <- (global_df_ses[i,3] - global_df_ses[i,4])/global_df_ses[i,5]
}

# plot check
global_df_ses_rast <- global_df_ses %>% 
  select(longitude,latitude,global_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(global_df_ses_rast)

# jun-aug local richness corrected ses ------------------------------------


# calculate the richness corrected ses
ja_src_ses_local <- list()

tic()
for (i in 1:100) {
  # pull out assemblage one by one
  ja_src_ses_local[[i]] <- ja_obs - local_ja_null[,i]
}
toc();beep(sound = 3)

ja_src_ses_local <- do.call(cbind,ja_src_ses_local)
ja_src_ses_local <- apply(ja_src_ses_local,1,median,na.rm = TRUE)

# create a matrix with the latitude position for each value
ja_src_local_rast <- latlon %>% 
  cbind(ja_src_ses_local) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(ja_src_local_rast)


# dec-feb local richness corrected ses ------------------------------------

# calculate the richness corrected ses
df_src_ses_local <- list()

tic()
for (i in 1:100) {
  # pull out assemblage one by one
  df_src_ses_local[[i]] <- df_obs - local_df_null[,i]
}
toc();beep(sound = 3)

df_src_ses_local <- do.call(cbind,df_src_ses_local)
df_src_ses_local <- apply(df_src_ses_local,1,median,na.rm = TRUE)

# create a matrix with the latitude position for each value
df_src_local_rast <- latlon %>% 
  cbind(df_src_ses_local) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(df_src_local_rast)


# jun-aug global richness corrected ses -----------------------------------

# calculate the richness corrected ses
global_ja_src_ses <- list()

tic()
for (i in 1:100) {
  # pull out assemblage one by one
  global_ja_src_ses[[i]] <- global_ja_obs - global_ja_null[,i]
 }
toc();beep(sound = 3)

global_ja_src_ses <- do.call(cbind,global_ja_src_ses)
global_ja_src_ses <- apply(global_ja_src_ses,1,median,na.rm = TRUE)

# create a matrix with the latitude position for each value
global_ja_src_ses_rast <- latlon %>% 
  cbind(global_ja_src_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(global_ja_src_ses_rast)


# dec-feb global richness corrected ses -----------------------------------

# calculate the richness corrected ses
global_df_src_ses <- list()

tic()
for (i in 1:100) {
  # pull out assemblage one by one
  global_df_src_ses[[i]] <- global_df_obs - global_df_null[,i]
}
toc();beep(sound = 3)

global_df_src_ses <- do.call(cbind,global_df_src_ses)
global_df_src_ses <- apply(global_df_src_ses,1,median,na.rm = TRUE)

# create a matrix with the latitude position for each value
global_df_src_ses_rast <- latlon %>% 
  cbind(global_df_src_ses) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")
plot(global_df_src_ses_rast)


# plot ses maps -----------------------------------------------------------
# jun-aug local -----------------------------------------------------------

ggplot(terra::mask(ja_ses_rast_local,
            World), 
       aes(x = local_ses)) + 
  geom_histogram() +
  xlim(-20,20)


(local_ses_ja <- ggplot() +
    geom_spatraster(data = mask(ja_ses_rast_local,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-10, 10),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",   
          legend.key.size = unit(1.25, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5))+  
    labs(fill = expression()) + 
    ggtitle(""))

# dec-feb local -----------------------------------------------------------

ggplot(terra::mask(df_ses_rast_local,
            World), 
       aes(x = local_ses)) + 
  geom_histogram() +
  xlim(-20,20)

(local_ses_df <- ggplot() +
    geom_spatraster(data = terra::mask(df_ses_rast_local,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-10, 10),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",   
          legend.key.size = unit(1.25, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5))+  
    labs(fill = expression()) + 
    ggtitle(""))


# plot figure together
(local_ses_figure <- ggarrange(local_ses_ja,
                               local_ses_df,
                                ncol = 1,
                                nrow = 2,
                                legend = "bottom",
                                common.legend = TRUE))

# save figure
ggsave(plot = local_ses_figure,
       "./chapter_1/figures/local_ses_figure.png",
       width = 8,
       height = 8)


# jun-aug global ----------------------------------------------------------

hist(mask(breed_ses_rast,
          World),xaxt='n', xlim=c(-50, 50))
axis(side=1, at=seq(-50, 50, by=10))

(global_ses_breed <- ggplot() +
    # geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = mask(breed_ses_rast,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-20, 20),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",   
          legend.key.size = unit(1.25, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5))+  
    labs(fill = expression()) + 
    ggtitle(""))


# dec-feb global ----------------------------------------------------------

hist(mask(df_ses_rast,
          World),xaxt='n', xlim=c(-100, 100))
axis(side=1, at=seq(-50, 50, by=10))

(global_ses_nonbreed <- ggplot() +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = mask(nonbreed_ses_rast,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-20, 20),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",   
          legend.key.size = unit(1.25, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5))+  
    labs(fill = expression()) + 
    ggtitle(""))

# plot figure together
(global_ses_figure <- ggarrange(global_ses_breed,
                                    global_ses_nonbreed,
                                    ncol = 1,
                                    nrow = 2,
                                    legend = "bottom",
                                    common.legend = TRUE))

# save figure
ggsave(plot = global_ses_figure,
       "./chapter_1/figures/global_ses_figure.png",
       width = 8,
       height = 8)


# plot richness corrected maps --------------------------------------------
# jun-aug local -----------------------------------------------------------


ggplot(mask(ja_src_local_rast,
            World), 
       aes(x = ja_src_ses_local)) + 
  geom_histogram() +
  xlim(-.10,.10)

(local_src_ses_breed <- ggplot() +
    geom_spatraster(data = mask(ja_src_local_rast,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-.05, .05),
                           oob = scales::squish
                           ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "none",
          axis.text   = element_text(size = 6))+ 
    labs(fill = expression()) + 
    ggtitle("Jun-Aug"))


# dec-feb local -----------------------------------------------------------

ggplot(mask(df_src_local_rast,
            World), 
       aes(x = df_src_ses_local)) + 
  geom_histogram() +
  xlim(-.10,.10)

(local_src_ses_df <- ggplot() +
    geom_spatraster(data = mask(df_src_local_rast,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-.05, .05),
                           breaks = c(
                                      -0.05,
                                      -0.025,
                                      0,
                                      0.025,
                                      0.05),
                           labels = c("-0.05",
                                      "-0.025",
                                      "0",
                                      "0.025",
                                      "0.05"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",
          axis.text   = element_text(size = 6),
          legend.text = element_text(size = 8) )+
    labs(fill = expression()) + 
    ggtitle("Dec-Feb"))

# plot figure together
# (loca_src_ses_figure <- ggarrange(local_src_ses_breed,
#                                   local_src_ses_df,
#                                 ncol = 1,
#                                 nrow = 2,
#                                 legend = "bottom",
#                                 common.legend = TRUE))


# diff
src_local_diff <- mask(ja_src_local_rast,World) - mask(df_src_local_rast,
     World)
hist(src_local_diff)
plot(src_local_diff)

(src_local_diff_plot <- ggplot() +
    geom_spatraster(data = terra::mask(src_local_diff,World)) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#D9D9D9",
      high = "#D6604D",
      midpoint = 0,# Center the scale at 3
      na.value = 'transparent',
      limits = c(-.1,.1),
      breaks = c(-0.1,
                 -0.05,
                 0,
                 0.05,
                 0.1),
      labels = c("-0.1",
                 "-0.05",
                 "0",
                 "0.05",
                 "0.1"),
      oob = scales::squish
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",
          axis.text   = element_text(size = 6),
          legend.text = element_text(size = 8))+ 
    labs(fill = expression("")) + 
    ggtitle("∆(Jun-Aug - Dec-Feb)"))



# plot figure together
(loca_src_ses_figure <- ggarrange(local_src_ses_breed,
                                  local_src_ses_df,
                                  src_local_diff_plot,
                                  ncol = 1,
                                  nrow = 3,
                                  legend = "bottom",
                                  common.legend = FALSE))


# save figure
ggsave(plot = loca_src_ses_figure,
       "./chapter_1/figures/loca_src_ses_figure.svg",
       width = 8,
       height = 8,
       dpi = 300)



# jun-aug global ----------------------------------------------------------

ggplot(mask(global_ja_src_ses_rast,
            World), 
       aes(x = global_ja_src_ses)) + 
  geom_histogram() +
  xlim(-.10,.10)

(global_src_ses_ja <- ggplot() +
   geom_spatraster(data = mask(global_ja_src_ses_rast,
                               World)) +
   scale_fill_paletteer_c("grDevices::Spectral",
                          na.value = "transparent",
                          direction = -1,
                          limits = c(-.06, .06),
                          oob = scales::squish) +
   coord_sf(crs = st_crs("+proj=robin"),
            expand = FALSE) +
   theme_minimal() + 
   theme(legend.position = "none",
         axis.text   = element_text(size = 6),
         legend.text = element_text(size = 8))+  
   labs(fill = expression()) + 
   ggtitle("Jun-Aug"))


# dec-feb global ----------------------------------------------------------

ggplot(mask(global_df_src_ses_rast,
            World), 
       aes(x = global_df_src_ses)) + 
  geom_histogram() +
  xlim(-.10,.10)

(global_src_ses_df <- ggplot() +
    geom_spatraster(data = mask(global_df_src_ses_rast,
                                World)) +
    scale_fill_paletteer_c("grDevices::Spectral",
                           na.value = "transparent",
                           direction = -1,
                           limits = c(-.06, .06),
                           breaks = c(-0.06,
                                      -0.03,
                                      0,
                                      0.03,
                                      0.06),
                           labels = c("-0.06",
                                      "-0.03",
                                      "0",
                                      "0.03",
                                      "0.06"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() +
    theme(legend.position = "bottom",
          axis.text   = element_text(size = 6),
          legend.text = element_text(size = 8))+
    labs(fill = expression()) + 
    ggtitle("Dec-Feb"))

glob_src_diff <- mask(global_ja_src_ses_rast,World) - mask(global_df_src_ses_rast,
                          World)
# (global_src_ses_figure <- ggarrange(global_src_ses_ja,
#                      global_src_ses_df,
#                      ncol = 1,
#                      nrow = 2,
#                      legend = "bottom",
#                      common.legend = TRUE))

# save figure
# ggsave(plot = global_src_ses_figure,
#        "./chapter_1/figures/global_src_ses_figure.png",
#        width = 8,
#        height = 8)



(src_global_diff_plot <- ggplot() +
    geom_spatraster(data = terra::mask(glob_src_diff,World)) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#D9D9D9",
      high = "#D6604D",
      midpoint = 0,# Center the scale at 3
      na.value = 'transparent',
      limits = c(-.1,.1),
      breaks = c(-0.1,
                 -0.05,
                 0,
                 0.05,
                 0.1),
      labels = c("-0.1",
                 "-0.05",
                 "0",
                 "0.05",
                 "0.1"),
      oob = scales::squish
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.position = "bottom",
          axis.text   = element_text(size = 6),
          legend.text = element_text(size = 8) 
    ) +  
    labs(fill = expression()) + 
    ggtitle("∆(Jun-Aug - Dec-Feb)"))

(null_maps_plot <- ((local_src_ses_breed / local_src_ses_df / src_local_diff_plot))|((global_src_ses_ja / global_src_ses_df / src_global_diff_plot)) &
    theme(plot.margin = margin(0, 0, 0, 0)))



# plot figure together
(null_maps_plot <- ggarrange(local_src_ses_breed,
                                  global_src_ses_ja,
                                  local_src_ses_df,
                                  global_src_ses_df,
                                  src_local_diff_plot,
                                  src_global_diff_plot,
                                  ncol = 2,
                                  nrow = 3,
                                  legend = "bottom",
                                  common.legend = FALSE))


# save figure
ggsave(plot = null_maps_plot,
       "./chapter_1/figures/null_maps_plot.svg",
       width = 8,
       height = 8,
       dpi = 300)







ggsave(plot = null_maps_plot,
       "./chapter_1/figures/null_maps_plot.svg",
       width = 7,
       height = 7)


# misc --------------------------------------------------------------------

# correlation plot between raw assemblage-level values and null model values


ja_local_null_val <- values(ja_src_local_rast)
df_local_null_val <- values(df_src_local_rast)

ja_global_null_val <- values(global_ja_src_ses_rast)
df_global_null_val <- values(global_df_src_ses_rast)

test  <- data.frame(
  ja_local = ja_fdist_local_values,
  df_local = df_fdist_local_values,
  ja_global = ja_fdist_global_values,
  df_global = df_fdist_global_values,
  ja_sr = ja_sr_values,
  df_sr = df_sr_values,
  ja_loc_null_val = ja_loc_null_val,
  df_loc_null_val = df_loc_null_val,
  ja_global_null_val = ja_global_null_val,
  df_global_null_val = df_global_null_val)

(p1 <- ggplot(assemblage_values,
              aes(x = ja_local,
                  y = ja_loc_null_val)) +
    geom_point(alpha = .4) +
    labs(x = "Raw Jun-Aug assemblage-level local distinctiveness",
         y = expression(paste("Null Jun-Aug assemblage-level local distinctiveness")))+
    theme_bw())

(p2 <- ggplot(assemblage_values,
              aes(x = df_local,
                  y = df_loc_null_val)) +
    geom_point(alpha = .4) +
    labs(x = "Raw Dec-Feb assemblage-level local distinctiveness",
         y = expression(paste("Null Dec-Feb assemblage-level local distinctiveness")))+
    theme_bw())

(p3 <- ggplot(assemblage_values,
              aes(x = ja_global,
                  y = ja_global_null_val)) +
    geom_point(alpha = .4) +
    labs(x = "Raw Jun-Aug assemblage-level global distinctiveness",
         y = expression(paste("Null Jun-Aug assemblage-global local distinctiveness")))+
    theme_bw())


(p4 <- ggplot(assemblage_values,
              aes(x = df_global,
                  y = df_global_null_val)) +
    geom_point(alpha = .4) +
    labs(x = "Raw Dec-Feb assemblage-level global distinctiveness",
         y = expression(paste("Null Dec-Feb assemblage-level global distinctiveness")))+
    theme_bw())


(sr_cor_plot2.0 <- ggarrange(
  p1,
  p2,
  p3,
  p4))

ggsave(plot = sr_cor_plot2.0,
       "./chapter_1/figures/sr_cor_plot2.0.svg",
       width = 9,
       height = 8)
# calculate FDist and species richness correlations

# local
cor.test(assemblage_values$ja_local,
         values(ja_src_local_rast),,
         method = 'spearman',
         exact= FALSE) # rho = 0.914774,  p-value < 2.2e-16

cor.test(assemblage_values$df_local,
         values(df_src_local_rast),
         method = 'spearman',
         exact= FALSE) # 0.9765657 , p-value < 2.2e-16

# global
cor.test(assemblage_values$ja_global,
         ja_global_null_val,
         method = 'spearman',
         exact= FALSE) # rho = 0.6648915 ,  p-value < 2.2e-16

cor.test(assemblage_values$df_global,
         df_global_null_val,
         method = 'spearman',
         exact= FALSE) # 0.7434766, p-value < 2.2e-16
