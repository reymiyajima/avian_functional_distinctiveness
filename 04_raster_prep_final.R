
# this script converts all the raster names and trait data to use the same taxonomy

# in this script the final rasters will have the label june-august (ja) or december-febraury (df) to designate where we assume a bird will be during those months. For example, during ja, species in the northern hemisphere are on their breeding grounds and southern hemisphere species are on their non-breeding grounds.



# libraries ---------------------------------------------------------------

#data manipulation
library(dplyr)
library(tidyverse)
library(janitor)
library(tictoc)
library(beepr)

#geospatial
library(terra)
library(tidyterra)
library(tmap)

# data --------------------------------------------------------------------

#clements 2023
clem_2023 <- read.csv("./chapter_1/data/trait_data/Clements-v2023-October-2023.csv") %>% 
  clean_names() %>% 
  dplyr::mutate(scientific_name = str_replace(scientific_name, " ", "_")) %>% 
  dplyr::select(scientific_name)

#functional trait data
trait_data_final <- read.csv('./chapter_1/data/trait_data/final_trait_dataframes/traits_impute_final_df.csv') %>% 
  rename(scientific_name = X) %>%
select(-starts_with("phylo_"))

savi_crosswalk <- read.csv("./chapter_1/data/trait_data/SAviTraits_database/database-files-v1.0/SAviTraits_1-0_3.csv")

#gowers distance matrix
funcdist <- readRDS("./chapter_1/data/gowers_distance/functional_gower_dist_final.rds") %>% 
  as.matrix()

#rasters
breeding_period_rstrs <- rast("./chapter_1/data/output/new_range_rasters/new_breed_rasters_2025.tif")

nonbreeding_period_rstrs <- rast("./chapter_1/data/output/new_range_rasters/new_nonbreed_rasters_2025.tif")
  
data('World')

latlon <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")%>% 
  select(longitude,
         latitude)

# raster prep -------------------------------------------------------------

#making sure the names in the raster files match the names in the gowers distance and trait data.

#breeding period rasters 

#preparing the taxonomy cross walk to match with the raster name. The taxonomy used is the eBird_Clements_v2023
taxa_cw <- savi_crosswalk %>% 
  mutate(old_raster_names = str_replace(BirdLife_v7, " ", "_"),
         new_raster_names = str_replace(eBird_Clements_v2022, " ", "_")) %>% 
  select(old_raster_names, new_raster_names) %>%
  filter(old_raster_names %in% names(breeding_period_rstrs)) %>% 
  arrange(old_raster_names) %>%
  distinct_all()
# 
# #identify which species in clem 2022 are different from clem 2023
# clem_diff <- setdiff(taxa_cw$new_raster_names, clem_2023$scientific_name) %>%
#   as.data.frame() %>%
#   dplyr::rename('clem22_names_to_fix' = '.') #181 names in the new_raster_names are changed

# #these will need to be looked up and converted
# write.csv(clem_diff, "./chapter_1/data/name_corrections/clem22_names_to_fix.csv", row.names = FALSE)

#import corrected names
clem_fixed <- read.csv("./chapter_1/data/name_corrections/clem22_names_to_fixed.csv") %>% 
  dplyr::mutate("clem_23" = str_replace(clem_23, " ", "_")) 

#join names to dataframe
taxa_cw_updated <- taxa_cw %>% 
  left_join(clem_fixed, 
            by = c('new_raster_names' = 'clem22_names_to_fix')) %>% 
  dplyr::mutate(subspecies = replace_na(subspecies, FALSE)) %>% 
  dplyr::filter(subspecies != TRUE)

#create charcter vectors of names, they should be equal lengths. Then use coalesce them to replace the NAs in clem_23 with the names in clem 22 because these names did not change

clem22_rast <- taxa_cw_updated$new_raster_names
clem23_rast <- taxa_cw_updated$clem_23

taxa_cw_updated$clem_23 <- coalesce(clem23_rast,
                                    clem22_rast) 

#Create a subset of breeding_rast and nonbreeding_rast using tidyterra::select with columns specified by old_raster_names in taxa_cw
breeding_reorder_rast <- breeding_period_rstrs %>% 
  tidyterra::select(taxa_cw_updated$old_raster_names)

#Overwriting raster names with the names that will match those in the Gower's distance matrix
names(breeding_reorder_rast) <- taxa_cw_updated$clem_23
breeding_rast_names <- names(breeding_reorder_rast)
                             
#checking which species in the gowers do not have rasters
sci_name <- colnames(funcdist) 
no_breed_rasters <- setdiff(sci_name, 
                            breeding_rast_names) #326 species do not have rasters. These appear to be the rasters of subspecies. We will omit them from the analysis.

#removing all the species in the gowers distance matrix that do not have breeding rasters.
columns_to_keep <- !(colnames(funcdist) %in% no_breed_rasters)
rows_to_keep <- !(colnames(funcdist) %in% no_breed_rasters)

gowers_distance <- funcdist[,columns_to_keep]
gowers_distance <- gowers_distance[rows_to_keep,] 

#turn into a dataframe for easier manipulation
gowers_distance_df <- gowers_distance %>% 
  as.data.frame()

#identifying which species have rasters and are not in the gowers distance
gower_names <- colnames(gowers_distance_df)
species_not_in_gow <- setdiff(breeding_rast_names, gower_names) #no rasters data for these species

#remove these rasters from the stack
breeding_rast_names_updated <- setdiff(breeding_rast_names,species_not_in_gow)

#checking to see if the names in the gowers are in the same order as the rasters
all(breeding_rast_names_updated %in% gower_names) #names match

#reorder
breeding_rast_names_updated_reordered <- gower_names[match(gower_names, sort(breeding_rast_names_updated))]
setequal(breeding_rast_names_updated_reordered,gower_names) #names are in order

#convert to dataframe to work with tidyterra select
breeding_rast_names_updated_reordered_df <- breeding_rast_names_updated_reordered %>% 
  as.data.frame() %>% 
  dplyr::rename('rast_names_updated' = '.')

breeding_reorder_rast_final <- breeding_reorder_rast %>% 
  tidyterra::select(breeding_rast_names_updated_reordered_df$rast_names_updated)

breed_map_test <- app(breeding_reorder_rast_final, sum, na.rm = TRUE)
plot(mask(breed_map_test,World))

# non-breeding ------------------------------------------------------------

#nonbreeding raster prep

# Create a subset of nonbreeding rasters using tidyterra::select with columns specified by old_raster_names in taxa_cw

nonbreeding_reorder_rast <- nonbreeding_period_rstrs %>% 
  tidyterra::select(any_of(taxa_cw_updated$old_raster_names))

#Overwriting raster names with the names that will match those in the Gower's distance matrix
names(nonbreeding_reorder_rast) <- taxa_cw_updated$clem_23

#nonbreeding raster prep
nonbreeding_rast_names <- names(nonbreeding_reorder_rast)

#identifying which species in the gower distance do not have rasters
no_nonbreed_rasters <- setdiff(nonbreeding_rast_names,
                               gower_names) #no rasters for these six species

#remove these rasters from the stack
nonbreeding_rast_names_updated <- setdiff(nonbreeding_rast_names,species_not_in_gow)

#checking to see if the names in the gowers are in the same order as the rasters
all(nonbreeding_rast_names_updated %in% gower_names) #names match

#change to have the same order as the gowers distance
nonbreeding_rast_names_updated_reordered <- gower_names[match(gower_names, sort(nonbreeding_rast_names_updated))]

setequal(nonbreeding_rast_names_updated_reordered,sort(gower_names)) #names are in order

#convert to dataframe to work with tidyterra select
nonbreeding_rast_names_updated_reordered_df <- nonbreeding_rast_names_updated_reordered %>% 
  as.data.frame() %>% 
  dplyr::rename('rast_names_updated' = '.')

nonbreeding_reorder_rast_final <- nonbreeding_reorder_rast %>% 
  tidyterra::select(nonbreeding_rast_names_updated_reordered_df$rast_names_updated)

nonbreed_test <- app(nonbreeding_reorder_rast_final, sum, na.rm = TRUE)
plot(mask(nonbreed_test,World))


# check if names are in same order
all(colnames(gowers_distance_df) == names(breeding_reorder_rast_final)) # false
all(colnames(gowers_distance_df) == names(nonbreeding_reorder_rast_final)) # false

# change order

breeding_reorder_rast_final <- breeding_reorder_rast_final[[match(colnames(gowers_distance_df), 
                                              names(breeding_reorder_rast_final))]]
all(colnames(gowers_distance_df) == names(breeding_reorder_rast_final)) # true

nonbreeding_reorder_rast_final <- nonbreeding_reorder_rast_final[[match(colnames(gowers_distance_df), 
                                                                  names(nonbreeding_reorder_rast_final))]]
all(colnames(gowers_distance_df) == names(nonbreeding_reorder_rast_final)) # true


# find max values
max(breeding_reorder_rast_final)
max(nonbreeding_reorder_rast_final) # max value is six for some reason

# pull values
breeding_reorder_rast_df <- values(breeding_reorder_rast_final) %>% 
  as.data.frame() %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(. > 1, 1, .)))

breeding_reorder_rast_final <- latlon %>% 
  cbind(breeding_reorder_rast_df) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")

nonbreeding_reorder_rast_df <- values(nonbreeding_reorder_rast_final) %>% 
  as.data.frame() %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(. > 1, 1, .)))

nonbreeding_reorder_rast_final <- latlon %>% 
  cbind(nonbreeding_reorder_rast_df) %>% 
  as_spatraster(xycols = 1:2,
                crs = "EPSG:4326")

max(breeding_reorder_rast_final)
max(nonbreeding_reorder_rast_final) # max value is one now

# save --------------------------------------------------------------------
#saving rasters
tic()

# this will be saved as ja_standardized_rasters_final to indicate we are referring to the months june-august (ja) when species  in the northern hemisphere are on their breeding grounds and southern hemisphere species are on their non-breeding grounds

writeRaster(breeding_reorder_rast_final,
            "./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif",
            overwrite = TRUE)

# this will be saved as df_standardized_rasters_final to indicate we are referring to the months december-febraury (df) when species  in the northern hemisphere are on their non-breeding grounds and southern hemisphere species are on their breeding grounds

writeRaster(nonbreeding_reorder_rast_final,
            "./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif",
            overwrite = TRUE)

#save new gowers distance
saveRDS(gowers_distance_df,"./chapter_1/data/gowers_distance/gowers_distance_final_df.rds")
beep()
toc() # takes an 1min to save