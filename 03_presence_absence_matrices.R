
# this script contains code for making species presence absence rasters.



# libraries ---------------------------------------------------------------

# time keeping and notifications
library(tictoc)
library(beepr)

# basic data manipulation
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

# geospatial
library(sf)
library(terra)
library(tidyterra)

# data --------------------------------------------------------------------

# geospatial data
breeding_shp <- list.files("./chapter_1/data/output/shape_files/breeding/",
                           pattern = ".shp",
                           full.names = TRUE)

non_breeding_shp <- list.files("./chapter_1/data/output/shape_files/non_breeding",
                               pattern = ".shp",
                               full.names = TRUE)

resident_shp <- list.files("./chapter_1/data/output/shape_files/resident",
                           pattern = ".shp",
                           full.names = TRUE)

# create sample raster
world_rast <- rast(extent = c(-180, 180, -90, 90), res = 1)

# breeding range presence-abence matrix -----------------------------------

#creating a function that turns each breeding shapefile into a spatial raster 
# tic()
# mapp_rasterise <- function(shapefile,
#                            target_raster,
#                            rast_field = "PRESENCE"){
# 
#   #Reading in the shape files using terra
#   my_dataframe <- vect(shapefile) %>%
#     #Converting them to a raster with a given target
#     rasterize(target_raster,
#               field = rast_field,
#               touches = TRUE) %>%
#     #converting to a dataframe with cell numbers and integer denoting presence
#     as.data.frame(na.rm = FALSE)
# 
#   #Assign a name based on the stripped file name
#   colnames(my_dataframe) <- str_remove(shapefile,
#                                        "./output/shape_files/breeding//") %>%
#     str_remove(".shp")
# 
#   #Spitting out finished product
#   return(my_dataframe)
# 
# }
# 
# #create a list that contains each species' breeding range presence-absence matrix
# breeding_ls <- lapply(X = breeding_shp,
#                       FUN = mapp_rasterise,
#                       target_raster = world_rast)
# 
# #turn into a dataframe
# breeding_df <- bind_cols(as.data.frame(world_rast,
#                                        xy = TRUE,
#                                        na.rm = FALSE)[,-3],
#                          breeding_ls) %>%
#   rename("latitude" = "y",
#          "longitude" = "x")
# 
# #replace NAs with 0
# breeding_df[is.na(breeding_df)] <- 0
# 
# beepr::beep()
# toc() #this whole processes takes ~22 seconds
# 
# # Saving a csv to avoid having to recreate dataframe
# write.csv(breeding_df,
#           "./output/species_breeding_distributions.csv",
#           row.names = FALSE)

#Reading in the finished dataframe
breeding_df <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")


# non-breeding presence-abence matrix -----------------------------------

#creating a function that turns each non-breeding shapefile into a spatial raster 
# tic()
# mapp_rasterise <- function(shapefile,
#                            target_raster,
#                            rast_field = "PRESENCE"){
# 
#   #Reading in the shape files using terra
#   my_dataframe <- vect(shapefile) %>%
#     #Converting them to a raster with a given target
#     rasterize(target_raster,
#               field = rast_field,
#               touches = TRUE) %>%
#     #converting to a dataframe with cell numbers and integer denoting presence
#     as.data.frame(na.rm = FALSE)
# 
#   #Assign a name based on the stripped file name
#   colnames(my_dataframe) <- str_remove(shapefile,
#                                        "./output/shape_files/non_breeding/") %>%
#     str_remove(".shp")
# 
#   #Spitting out finished product
#   return(my_dataframe)
# 
# }
# 
# #create a list that contains each species' breeding range presence-absence matrix
# non_breeding_ls <- lapply(X = non_breeding_shp,
#                           FUN = mapp_rasterise,
#                           target_raster = world_rast)
# 
# #turn into a dataframe
# non_breeding_df <- bind_cols(as.data.frame(world_rast,
#                                            xy = TRUE,
#                                            na.rm = FALSE)[,-3],
#                              non_breeding_ls)
# #
# non_breeding_df <- rename(non_breeding_df,
#                           "longitude" = "x",
#                           "latitude" = "y")
# 
# #replace NAs with 0
# non_breeding_df[is.na(non_breeding_df)] <- 0
# beepr::beep()
# toc() #takes ~70 seconds to run
# 
# # Saving a csv to avoid having to recreate dataframe
# write.csv(non_breeding_df,
#           "./output/species_non_breeding_distributions.csv",
#           row.names = FALSE)


#reading non-breeding dataframe
nonbreeding_df <- read.csv("./chapter_1/data/output/species_non_breeding_distributions.csv")


# resident range presence-abence matrix  ----------------------------------

#creating a function that turns each resident shapefile into a spatial raster 
# tic()
# mapp_rasterise <- function(shapefile,
#                            target_raster,
#                            rast_field = "PRESENCE"){
# 
#   #Reading in the shape files using terra
#   my_dataframe <- vect(shapefile) %>%
#     #Converting them to a raster with a given target
#     rasterize(target_raster,
#               field = rast_field,
#               touches = TRUE) %>%
#     #converting to a dataframe with cell numbers and integer denoting presence
#     as.data.frame(na.rm = FALSE)
# 
#   #Assign a name based on the stripped file name
#   colnames(my_dataframe) <- str_remove(shapefile,
#                                        "./output/shape_files/resident/") %>%
#     str_remove(".shp")
# 
#   #Spitting out finished product
#   return(my_dataframe)
# 
# }
# 
# #create a list that contains each species' resident range presence-absence matrix
# resident_ls <- lapply(X = resident_shp,
#                       FUN = mapp_rasterise,
#                       target_raster = world_rast)
# 
# #turn into a dataframe
# resident_df <- bind_cols(as.data.frame(world_rast,
#                                        xy = TRUE,
#                                        na.rm = FALSE)[,-3],
#                          resident_ls)
# 
# #change NAs to 0
# resident_df <- rename(resident_df,
#                       "longitude" = "x",
#                       "latitude" = "y")
# 
# 
# resident_df[is.na(resident_df)] <- 0
# beep()
# toc() #takes ~4 min to run
# 
# # Saving a csv to avoid having to recreate dataframe
# write.csv(resident_df,
#           "./output/species_resident_distributions.csv",
#           row.names = FALSE)

#reading in dataframe
resident_df <- read.csv("./chapter_1/data/output/species_resident_distributions.csv")

# Identify which species have ranges that cross the equator ---- --------

#get lat and long coordinates for each site
longlat <- breeding_df %>% 
  select(longitude,
         latitude) 

# for june identify which species have a breeding range above 30 degrees in the northern hemisphere. We will keep these species full ranges.

# inspect the breeding range distributions
breeding_ranges <- breeding_df %>% 
  as_spatraster(crs = 'EPSG:4326') # 1635 birds
plot(mask(app(breeding_ranges,sum),World)) # max number in a cell: 199

# inspect the breeding range distributions in the northern hemisphere
nh_breeding_rast <- breeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude < 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') # 1349 birds birds

plot(mask(app(nh_breeding_rast,sum),World),
     main = 'breeding range distributions in the northern hemisphere') # max number in a cell: 199

# inspect the breeding range distributions in the southern hemisphere
sh_breeding_rast <- breeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude > 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') # 356 birds

plot(mask(app(sh_breeding_rast,sum),World),
     main = 'breeding range distributions in the southern hemisphere') # max number in a cell: 38

# inspect the breeding range distributions
nonbreeding_ranges <- nonbreeding_df %>% 
  as_spatraster(crs = 'EPSG:4326') # 1635 birds
plot(mask(app(nonbreeding_ranges,sum),World),
     main = 'nonbreeding range distributions') # max number in a cell: 194

# inspect the nonbreeding range distributions in the northern hemisphere
nh_nonbreeding_rast <- nonbreeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude < 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') # 1405 birds

plot(mask(app(nh_nonbreeding_rast,sum),World),
     main = 'nonbreeding range distributions in the northern hemisphere') # max number in a cell: 194

# inspect the nonbreeding range distributions in the southern hemisphere
sh_nonbreeding_rast <- nonbreeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude > 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') # 1405 birds

plot(mask(app(sh_nonbreeding_rast,sum),World),
     main = 'nonbreeding range distributions in the southern hemisphere') # max number in a cell: 124


# many non-breeding ranges are cross equatorial, find how many non-breeding ranges cross the equator

nonbreeding_both_hem <- nonbreeding_df %>%
  dplyr::filter(latitude < 10) %>% 
  dplyr::filter(latitude > -10) %>% 
  dplyr::select_if(~any(. > 0)) %>% 
  colnames() # 749 birds

nonbreeding_both_hem_rast <- nonbreeding_df %>% 
  dplyr::select(all_of(nonbreeding_both_hem)) %>% 
  as_spatraster(crs = 'EPSG:4326') # 1405 birds

plot(mask(app(nonbreeding_both_hem_rast,sum),World),
     main = 'cross equatorial nonbreeding range distributions') # max number in a cell: 144 

# find birds in who breed in the northern hemisphere who have a cross equatorial nonbreeding range
nh_breeding_names <- names(nh_breeding_rast)
nonbreeding_both_hem_names <- names(nonbreeding_both_hem_rast)

check <- nh_breeding_names[nh_breeding_names %in% nonbreeding_both_hem_names] #559 birds have a breeding range in the northern hem and a cross equatorial nonbreeding range

# these 559 nonranges will need to be removed 
sh_nonbreeding_names <- nonbreeding_df %>% 
  dplyr::select(!all_of(check)) %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude > 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  colnames()

sh_nonbreeding_rast <- nonbreeding_df %>% 
  dplyr::select(longitude,
                latitude,
                all_of(sh_nonbreeding_names)) %>% 
  as_spatraster(crs = 'EPSG:4326') # 357 ranges

plot(mask(app(sh_nonbreeding_rast,sum),World),
     main = 'Southern hemisphere nonbreeding ranges') # 53

# northern hem nonbreeding ranges
nh_nonbreeding_names <- nonbreeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude < 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  colnames()

nh_nonbreeding_rast <- nonbreeding_df %>%
  dplyr::select(all_of(nh_nonbreeding_names)) %>% 
  as_spatraster(crs = 'EPSG:4326') # 1405 birds

plot(mask(app(nh_nonbreeding_rast,sum),World),
     main = 'nonbreeding range distributions in the northern hemisphere') # max number in a cell: 194


# rasterize them to inspect
# check_rast <- breeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(breed_equator_n_hem)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "breeding ranges of species in the northern hemisphere")


# nonbreeding ranges below 0 degrees
nonbreed_equator_s_hem <- nonbreeding_df %>% 
  dplyr::filter(latitude < 0) %>% 
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>% 
  colnames() # there are 699 birds, however these include transequatorial ranges.

# rasterize them to inspect
# check_rast <- nonbreeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(nonbreed_equator_s_hem)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "nonbreeding ranges including  transequatorial ranges")

# identify how many ranges cross the equator
nonbreed_both_hem <- nonbreeding_df %>% 
  dplyr::filter(latitude > -10) %>% 
  dplyr::filter(latitude < 10) %>% 
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>% 
  colnames() # there are 749 ranges that cross the equator

# rasterize them to inspect
# check_rast <- nonbreeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(nonbreed_both_hem)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "nonbreeding ranges in both hemispheres")

# identify how many species who breed in the northern hemisphere have cross equatorial range
check <- breed_equator_n_hem_names[breed_equator_n_hem_names %in% nonbreed_both_hem] # 559

# rasterize them to inspect
# check_rast <- nonbreeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(check)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "nonbreeding ranges of species who breed in the northern hemisphere")
# plot(mask(check_rast,World),
#      main = "nonbreeding ranges of species who breed in the northern hemisphere")

# Remove names from these species from nonbreed_equator_s_hem
nonbreed_equator_s_filtered <- nonbreed_equator_s_hem[!nonbreed_equator_s_hem %in% check] #357

nonbreed_equator_s_filtered_df <- nonbreeding_df %>%
  dplyr::select(longitude,
                latitude,
                any_of(nonbreed_equator_s_filtered))

# rasterize them to inspect
# check_rast <- nonbreeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(filtered_names)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "nonbreeding ranges without cross equatorial species")

jul_names <-  unique(c(colnames(breed_equator_n_hem),nonbreed_equator_s_filtered)) #1608


# for jan identify which species have a breeding range above 30 degrees in the northern hemisphere. We will keep these species full ranges.

# nonbreeding ranges above 0 degrees
nonbreed_equator_n_names <- nonbreeding_df %>% 
  dplyr::filter(latitude > 0) %>% 
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>% 
  colnames() # there are 1405 birds keep these full ranges

nonbreed_equator_n_hem <- nonbreeding_df %>%
  dplyr::select(longitude,
                latitude,
                any_of(nonbreed_equator_n_names))

# rasterize them to inspect
# check_rast <- nonbreeding_df %>%
#   dplyr::select(longitude,
#                 latitude,
#                 any_of(nonbreed_equator_n_hem)) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "nonbreeding ranges of species in the northern hemisphere")

#breeding ranges below 0 degrees
breed_equator_s_hem <- breeding_df %>%
  dplyr::mutate(across(.cols = everything(),
                       .fns = ~ifelse(latitude > 0, 0, .))) %>%
  dplyr::select(!c('longitude','latitude')) %>%
  dplyr::select_if(~any(. > 0)) %>%
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) # 356

# rasterize them to inspect
# check_rast <- breeding_df %>%
#   dplyr::mutate(across(.cols = everything(),
#                        .fns = ~ifelse(latitude > 0, 0, .))) %>%
#   dplyr::select(!c('longitude','latitude')) %>%
#   dplyr::select_if(~any(. > 0)) %>%
#   bind_cols(longlat) %>%
#   dplyr::relocate(c('longitude',
#                     'latitude'),
#                   .before = 1) %>%
#   as_spatraster( crs = 'EPSG:4326' )
# plot(mask(app(check_rast,sum),World),
#      main = "breeding ranges in the southern hemisphere")

jan_names <-  unique(c(nonbreed_equator_n_names,
                       colnames(breed_equator_s_hem))) #1688

length(unique(c(jan_names,jul_names))) #2000 all mirgants are mapped

# rasterize ---------------------------------------------------------------

#this block of code turn the site x species dataframe into a gridded raster
# 
# #northern hemisphere breeding ranges
# nh_breed_rast <- as_spatraster(breed_equator_n_hem, crs = 'EPSG:4326') 
# plot(mask(app(nh_breed_rast,sum), World),
#      main = "northern hemisphere breeding ranges") # looks good
# 
# # southern hemisphere breeding ranges
# sh_breed_rast <- as_spatraster(breed_equator_s_hem, crs = 'EPSG:4326') 
# plot(mask(app(sh_breed_rast,sum), World),
#      main = "southern hemisphere breeding ranges") # looks good
# 
# #northern hemisphere nonbreeding ranges
# nh_nonbreeding_rast <- as_spatraster(nonbreed_equator_n_hem, crs = 'EPSG:4326') 
# plot(mask(app(nh_nonbreeding_rast,sum), World),
#      main = 'northern hemisphere nonbreeding ranges') # looks good
# 
# #southern hemisphere nonbreeding ranges
# sh_nonbreed_rast <- as_spatraster(nonbreed_equator_s_filtered_df, crs = 'EPSG:4326') 
# plot(mask(app(sh_nonbreed_rast,sum), World),
#      main = 'southern hemisphere nonbreeding ranges' ) # looks good
# 
# 
# # northern hemisphere breeding ranges
# nh_breeding_mask <- mask(nh_breeding_rast,
#                          World)
# 
# # southern hemisphere nonbreeding ranges
# sh_nonbreeding_mask <- mask(sh_nonbreeding_rast,
#                             World)

# resident ranges
resident_rast <- as_spatraster(resident_df, crs = 'EPSG:4326')
plot(mask(app(resident_rast,sum), World),
     main = 'resident ranges' ) # looks good

# creating new breeding rasters -------------------------------------------

#combine northern breeding and resident shapefiles together

# Now merging the breeding rasters with the resident rasters

northern_species <- c(names(nh_breeding_rast),
                      names(resident_rast)) %>%
  unique() # 11112

southern_species <- c(names(sh_nonbreeding_rast),
                      names(resident_rast)) %>%
  unique() # 10669


# writing new rasters that combines a species' breeding and resident range for the northern hemisphere

tic()
for(i in seq_along(northern_species)){

  if(northern_species[i] %in% names(nh_breeding_rast) & northern_species[i] %in% names(resident_rast)){

    sp_rast <- app(c(nh_breeding_rast[[northern_species[i]]],
                     resident_rast[[northern_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(northern_species[i] %in% names(nh_breeding_rast)){
      sp_rast <- nh_breeding_rast[[northern_species[i]]]
    }else{
      sp_rast <- resident_rast[[northern_species[i]]]
    }
  }

  names(sp_rast) <- northern_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/northern_species_rasters_breed_2025/",
                     northern_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", northern_species[i], " | ", i, "/", length(northern_species)))
}
beep()
toc() # takes ~3 min

# writing new rasters that combines a species' nonbreeding and resident range for the southern hemisphere
tic()
for(i in seq_along(southern_species)){

  if(southern_species[i] %in% names(sh_nonbreeding_rast) & southern_species[i] %in% names(resident_rast)){

    sp_rast <- app(c(sh_nonbreeding_rast[[southern_species[i]]],
                     resident_rast[[southern_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(southern_species[i] %in% names(sh_nonbreeding_rast)){
      sp_rast <- sh_nonbreeding_rast[[southern_species[i]]]
    }else{
      sp_rast <- resident_rast[[southern_species[i]]]
    }
  }

  names(sp_rast) <- southern_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/southern_species_rasters_nonbreed_2025/",
                     southern_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", southern_species[i], " | ", i, "/", length(southern_species)))
}
beep()
toc() #takes 2 min

#reading in new rasters
northern_species_rast <- list.files("./chapter_1/data/output/new_range_rasters/northern_species_rasters_breed_2025/",
                         pattern = "[.]tif",
                         full.names = TRUE) %>%
  rast()
# plot(mask(app(northern_species_rast, sum), World))
#reading in new rasters
southern_species_rast <- list.files("./chapter_1/data/output/new_range_rasters/southern_species_rasters_nonbreed_2025/",
                                    pattern = "[.]tif",
                                    full.names = TRUE) %>%
  rast()


#merg the new rasters to create a final raster set for breeding period

unique_species <- c(names(northern_species_rast),
                    names(southern_species_rast)) %>%
  unique()

tic()
for(i in seq_along(unique_species)){

  if(unique_species[i] %in% names(northern_species_rast) &
     unique_species[i] %in% names(southern_species_rast)){

    sp_rast <- app(c(northern_species_rast[[unique_species[i]]],
                     southern_species_rast[[unique_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(unique_species[i] %in% names(northern_species_rast)){
      sp_rast <- northern_species_rast[[unique_species[i]]]
    }else{
      sp_rast <- southern_species_rast[[unique_species[i]]]
    }
  }

  names(sp_rast) <- unique_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/new_breeding_rasters_2025/",
                     unique_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", unique_species[i], " | ", i, "/", length(unique_species)))
}
beep() #takes ~7 min
toc()

#reading in new rasters
new_breed_rast <- list.files("./chapter_1/data/output/new_range_rasters/new_breeding_rasters_2025/",
                                    pattern = "[.]tif",
                                    full.names = TRUE) %>%
  rast() #1182

# creating new nonbreeding rasters ----------------------------------------

#combine northern hemisphere breeding, southern hemisphere nonbreeding, and resident shapefiles together. These raster will represent the boreal breeding season

# Now merging the breeding rasters with the resident rasters

northern_species <- c(names(nh_nonbreeding_rast),
                      names(resident_rast)) %>%
  unique()

southern_species <- c(names(sh_breeding_rast),
                      names(resident_rast)) %>%
  unique() 


# writing new rasters that combines a species' breeding and resident range for the northern hemisphere

tic()
for(i in seq_along(northern_species)){

  if(northern_species[i] %in% names(nh_nonbreeding_rast) &
     northern_species[i] %in% names(resident_rast)){

    sp_rast <- app(c(nh_nonbreeding_rast[[northern_species[i]]],
                     resident_rast[[northern_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(northern_species[i] %in% names(nh_nonbreeding_rast)){
      sp_rast <- nh_nonbreeding_rast[[northern_species[i]]]
    }else{
      sp_rast <- resident_rast[[northern_species[i]]]
    }
  }

  names(sp_rast) <- northern_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/northern_species_rasters_nonbreed_2025/",
                     northern_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", northern_species[i], " | ", i, "/", length(northern_species)))
}
beep()
toc() # takes 2 min


# writing new rasters that combines a species' nonbreeding and resident range for the southern hemisphere
tic()
for(i in seq_along(southern_species)){

  if(southern_species[i] %in% names(sh_breeding_rast) &
     southern_species[i] %in% names(resident_rast)){

    sp_rast <- app(c(sh_breeding_rast[[southern_species[i]]],
                     resident_rast[[southern_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(southern_species[i] %in% names(sh_breeding_rast)){
      sp_rast <- sh_breeding_rast[[southern_species[i]]]
    }else{
      sp_rast <- resident_rast[[southern_species[i]]]
    }
  }

  names(sp_rast) <- southern_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/southern_species_rasters_breed_2025/",
                     southern_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", southern_species[i], " | ", i, "/", length(southern_species)))
}
beep()
toc() #takes 2 min

#reading in new rasters
northern_species_rast <- list.files("./chapter_1/data/output/new_range_rasters/northern_species_rasters_nonbreed_2025/",
                         pattern = "[.]tif",
                         full.names = TRUE) %>%
  rast()

#reading in new rasters
southern_species_rast <- list.files("./chapter_1/data/output/new_range_rasters/southern_species_rasters_breed_2025/",
                                    pattern = "[.]tif",
                                    full.names = TRUE) %>%
  rast()

# #merg the new rasters to create a final raster set for nonbreeding period

unique_species <- c(names(northern_species_rast),
                    names(southern_species_rast)) %>%
  unique() 

tic()
for(i in seq_along(unique_species)){

  if(unique_species[i] %in% names(northern_species_rast) &
     unique_species[i] %in% names(southern_species_rast)){

    sp_rast <- app(c(northern_species_rast[[unique_species[i]]],
                     southern_species_rast[[unique_species[i]]]),
                   fun = "max",
                   na.rm = TRUE)
  }else{
    if(unique_species[i] %in% names(northern_species_rast)){
      sp_rast <- northern_species_rast[[unique_species[i]]]
    }else{
      sp_rast <- southern_species_rast[[unique_species[i]]]
    }
  }

  names(sp_rast) <- unique_species[i]

  writeRaster(sp_rast,
              paste0("./chapter_1/data/output/new_range_rasters/new_nonbreeding_rasters_2025/",
                     unique_species[i],
                     ".tif"),
              overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TFW=YES"))

  print(paste0("Finished merging ", unique_species[i], " | ", i, "/", length(unique_species)))
}
beep() #takes 8 min
toc()


#reading in new rasters
new_nonbreed_rast <- list.files("./chapter_1/data/output/new_range_rasters/new_nonbreeding_rasters_2025/",
                             pattern = "[.]tif",
                             full.names = TRUE) %>%
  rast() # 11175


# add missing -------------------------------------------------------------

# names in the breed stack that are not in nonbreed stack
missing_breed <- setdiff(names(new_breed_rast),
                         names(new_nonbreed_rast)) # 9 species with breeding ranges are missing their a range in nonbreed state

# missing nonbreeding ranges 
missing_breed_rast <- breeding_df %>% 
  select(any_of(missing_breed)) %>% # 8 of these don't have a nonbreeding rast 
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') 

plot(mask(missing_breed_rast,World)) 
plot(mask(new_nonbreed_rast[["missing_nonbreed_rast"]],World))

# check <- resident_df %>% # no resident ranges
#   dplyr::select(any_of(names(missing_breed_rast)))

# add missing species to stack
new_nonbreed_rastII <- c(new_nonbreed_rast,
                         missing_breed_rast) # 11183 birds

# names in nonbreed stack that are not in the nonbreed stack
missing_nonbreed <- setdiff(names(new_nonbreed_rast),
                            names(new_breed_rast))

# missing breeding ranges 
missing_nonbreed_rast <- nonbreeding_df %>% # 
  dplyr::select(any_of(missing_nonbreed)) %>% 
  bind_cols(longlat) %>%
  dplyr::relocate(c('longitude',
                    'latitude'),
                  .before = 1) %>% 
  as_spatraster(crs = 'EPSG:4326') 

plot(mask(missing_nonbreed_rast,World))

# add missing species to stack
new_breed_rastII <- c(new_breed_rast,
                      missing_nonbreed_rast) #11183

setdiff(names(new_breed_rastII), # add "Leucocarbo_carunculatus" to new_nonbreed_rastII
        names(new_nonbreed_rastII))

setdiff(names(new_nonbreed_rastII), # add "Leucocarbo_carunculatus" to new_nonbreed_rastII
        names(new_breed_rastII)) # add "Sporophila_iberaensis" to new_breed_rastII

Leucocarbo_carunculatus_rast <- new_breed_rastII[["Leucocarbo_carunculatus"]]
Sporophila_iberaensis_rast <- new_nonbreed_rastII[["Sporophila_iberaensis"]]

new_nonbreeding_rast <- c(new_nonbreed_rastII,
                          Leucocarbo_carunculatus_rast)

new_breeding_rast <- c(new_breed_rastII,
                       Sporophila_iberaensis_rast)

# save rasters 
writeRaster(new_breeding_rast, "./chapter_1/data/output/new_range_rasters/new_breed_rasters_2025.tif", overwrite = TRUE)
writeRaster(new_nonbreeding_rast, "./chapter_1/data/output/new_range_rasters/new_nonbreed_rasters_2025.tif", overwrite = TRUE)

# writeRaster(new_breed_rast, "./chapter_1/data/output/new_range_rasters/old_breeding_rasters_2025.tif", overwrite = TRUE)
# writeRaster(new_nonbreed_rast, "./chapter_1/data/output/new_range_rasters/old_nonbreeding_rasters_2025.tif", overwrite = TRUE)
# writeRaster(new_breed_rastII, "./chapter_1/data/output/new_range_rasters/new_breed_rasters_2025.tif", overwrite = TRUE)
# writeRaster(new_nonbreed_rastII, "./chapter_1/data/output/new_range_rasters/new_nonbreed_rasters_2025.tif", overwrite = TRUE)



