# identifying the proportion of migrants in a cell

# libraries ---------------------------------------------------------------

library(terra)
library(sf)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(paletteer)
library(ggpubr)
library(tmap)

# data --------------------------------------------------------------------

ja_period_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif") 
df_period_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif")

savi_crosswalk <- read.csv("./chapter_1/data/trait_data/SAviTraits_database/database-files-v1.0/SAviTraits_1-0_3.csv")

#species breeding range data
breeding_df <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")

#species nonbreeding range data
nonbreeding_df <- read.csv("./chapter_1/data/output/species_non_breeding_distributions.csv")

#resident range data
resident_df <- read.csv("./chapter_1/data/output/species_resident_distributions.csv")

# mask
data("World")

# identify resident and migrant species -----------------------------------

# getting current taxonomy names 
new_raster_names <- savi_crosswalk$eBird_Clements_v2022 
new_raster_names <- gsub(' ','_', new_raster_names) %>% 
  as.data.frame() %>% 
  rename('new_raster_names' = '.')

#getting breeding and nonbreeding names
breeding_names <- colnames(breeding_df[-c(1,2)]) #removing longitutde and latitude column

nonbreeding_names <- colnames(nonbreeding_df[-c(1,2)]) #removing longitutde and latitude column

#creating a list of migrant,names

#1635 species have breeding range data and 1687 species have wintering range data

#creating a list of species that have both breeding and wintering range data. These species will be classified as migrants
migrant_names_list <- c(breeding_names,nonbreeding_names) %>% 
  unique()

migrant_names_list_df <- migrant_names_list %>%
  str_replace("_"," ") %>% 
  as.data.frame() %>% 
  rename('BirdLife_v7' = '.')

#find all names in migrant_names_list that do not match names in new_raster_names
name_diff <- setdiff(migrant_names_list,
                     new_raster_names$new_raster_names) # 107 names changed

migrant_names_join <- dplyr::left_join(migrant_names_list_df,
                                       savi_crosswalk,
                                       by = 'BirdLife_v7') 

#saving this df to be used for later analyses comparing migrants to resident species
# write.csv(migrant_names_join,
#           "./output/migrant_names_join.csv",
#           row.names = FALSE)

migrant_names_join <- read.csv("./chapter_1/data/output/migrant_names_join.csv")

#extracting all the updated names
migrant_names_list_updated <- migrant_names_join$eBird_Clements_v2022
migrant_names_list_updated <- sub(" ", "_", migrant_names_list_updated)

# idenifty if there are any different names
# breed_name_diff <- setdiff(migrant_id_final$species,
#                      names(breeding_period_rast)) %>% 
#   as.data.frame()  %>% 
#   rename('names_to_change' = '.') # 23 names are different
# 
# nonbreed_name_diff <- setdiff(migrant_names_list_updated,
#                            names(nonbreeding_period_rast)) %>% 
#   as.data.frame() # 23 names are different

# manually update the names
# write.csv(breed_name_diff,
#           row.names = FALSE,
#           col.names = TRUE,
#           "./chapter_1/data/migrant_id/breed_name_diff.csv")

# read in new names
name_diff <- read.csv("./chapter_1/data/migrant_id/breed_name_diff.csv") %>% 
  na.omit() %>% 
  rename('old_names' = 'names_to_change')

# replace the old names
migrant_names_list_updated_df <- migrant_names_list_updated %>% 
  as.data.frame() %>% 
  rename('old_names' = '.')

migrant_id <- migrant_names_list_updated_df %>% 
  left_join(name_diff) %>% 
  unique()

old_names <- migrant_id$old_names
new_names <- migrant_id$updated_name

migrant_id_final <- coalesce(new_names,old_names) %>%
  as.data.frame() %>% 
  unique() %>% 
  na.omit() %>% 
  rename('species' = '.')# there are 1951 migrant species identifed


# write.csv(migrant_id_final,
#           row.names = FALSE,
#           col.names = TRUE,
#           "./chapter_1/data/migrant_id/migrant_id_final.csv")

# turn spatraster into a dataframe
ja_period_df <- ja_period_rast %>% 
  as.data.frame()

ja_migrant_df <- ja_period_df %>% 
  select(contains(migrant_id_final$species))

# replace zeros with nas
ja_period_df[ja_period_df == 0] <- NA
ja_migrant_df[ja_migrant_df == 0] <- NA

# get site species richness values 
site_sr <- apply(ja_period_df, 1, sum, na.rm = TRUE) %>% 
  as.data.frame() %>% 
  rename('site_sr' = '.')

# migrant richness values
migrant_ja_sr <- apply(ja_migrant_df, 1, sum, na.rm = TRUE) %>% 
  as.data.frame() %>% 
  rename('migrant_sr' = '.')

# create a data frame with proportion of migrants in each site
ja_prop_migrants <- migrant_ja_sr$migrant_sr/site_sr$site_sr

ja_migrant_prop <- breeding_df %>% 
  select(longitude, latitude) %>% 
  bind_cols(site_sr, 
            migrant_ja_sr,
            ja_prop_migrants = ja_prop_migrants) %>%
  mutate(migrant_sr = as.numeric(migrant_ja_sr$migrant_sr))

# write.csv(breeding_migrant_prop, row.names = FALSE, "./chapter_1/data/migrant_id/breeding_migrant_prop.csv")
 
ja_migrant_prop_rast <- tidyterra::as_spatraster(ja_migrant_prop)

# add crs
crs(ja_migrant_prop_rast) <- "EPSG:4326"


(ja_mig <- ggplot() +
    tidyterra::geom_spatraster(data = mask(ja_migrant_prop_rast[[3]], World)) +
    scale_fill_paletteer_c("grDevices::Viridis",
                           na.value = 'transparent') +
    coord_sf(crs = st_crs("+proj=robin"), expand = FALSE) + 
    theme_minimal() +
    theme(legend.position = "bottom") +
    labs(fill = expression()) +
    ggtitle(''))


#### do this for the non-breeding period ###

# turn spatraster into a dataframe
df_period_df <- df_period_rast %>% 
  as.data.frame()

df_migrant_df <- df_period_df %>% 
  select(contains(migrant_id_final$species))

# replace zeros with nas
df_period_df[df_period_df == 0] <- NA
df_migrant_df[df_migrant_df == 0] <- NA

# get site species richness values 
df_site_sr <- apply(df_period_df, 1, sum, na.rm = TRUE) %>% 
  as.data.frame() %>% 
  rename('site_sr' = '.')

# migrant richness values
migrant_df_sr <- apply(df_migrant_df, 1, sum, na.rm = TRUE) %>% 
  as.data.frame() %>% 
  rename('migrant_sr' = '.')

# create a data frame with proportion of migrants in each site
df_prop_migrants <- migrant_df_sr$migrant_sr/df_site_sr$site_sr

df_migrant_prop <- nonbreeding_df %>% 
  select(longitude, latitude) %>% 
  bind_cols(df_site_sr, 
            migrant_df_sr,
            df_prop_migrants = df_prop_migrants) %>%
  mutate(migrant_df_sr = as.numeric(migrant_df_sr$migrant_sr))

# write.csv(nonbreeding_migrant_prop, row.names = FALSE, "./chapter_1/data/migrant_id/nonbreeding_migrant_prop.csv")

# make a spatraster of migrant proportion at a site
df_migrant_prop_rast <- tidyterra::as_spatraster(df_migrant_prop)

crs(df_migrant_prop_rast) <- "EPSG:4326"


(df_mig <- ggplot() +
    tidyterra::geom_spatraster(data = mask(df_migrant_prop_rast[[3]], World)) +
    scale_fill_paletteer_c("grDevices::Viridis",
                           na.value = 'transparent') +
    coord_sf(crs = st_crs("+proj=robin"), expand = FALSE) + 
    theme_minimal() +
    theme(legend.position = "bottom") +
    labs(fill = expression()) +
    ggtitle(''))

(maps <- ggarrange(ja_mig, df_mig, 
                  ncol = 2, nrow = 1,
                  common.legend = TRUE,
                  legend = 'bottom'))

# ggsave(plot = maps, "./chapter_1/figures/proportion_of_migrants.png",
#        width = 8,
#        height = 3)
