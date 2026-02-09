# functional distinctiveness calculations

# this script provides code to calculate species local and global distinctiveness 

# libraries ---------------------------------------------------------------

#Time keeping and notifications
library(tictoc)
library(beepr)

#Basic data manipulation
library(dplyr)
library(tidyr)

#Geospatial
library(terra)
library(tidyterra)
library(tmap)

#Functional distinctiveness 
library(funrar)


# data --------------------------------------------------------------------

# geospatial

# load in presence absence rasters for both time periods

# june-august (ja)
ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/breeding_standardized_rasters_final.tif")

# december-february (df)
df_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/nonbreeding_standardized_rasters_final.tif")

# used for masking
data('World') # comes from the tmap package

# gowers distance matrix
gow_dist_mat <- readRDS("./chapter_1/data/gowers_distance/gowers_distance_final_df.rds") %>% 
  as.matrix() 


# species-level local distinctiveness -------------------------------------
# june-august local functional distinctiveness ----------------------------


# convert spatraster to a matrix of values. order of these must be retained
ja_mat <- values(ja_rast)

# convert NaNs to zeros
ja_mat[is.nan(ja_mat)] <- 0
# any(is.nan(breeding_mat)) false

# List to take matrix chunks
ja_sitexspp_fd_vals_ls <- list()

# break up the site x sp matrix into chunks to iterate over. this makes it so my computer won't crash

mat_chunks_df <- data.frame(from = seq(from = 1, 
                                       to = 64800, 
                                       by = 6480),
                            to = seq(from = 6480, 
                                     to = 64800, 
                                     by = 6480))


# loop through and calculate distinctiveness for each chuck for june-august
tic("Calculating distinctiveness for each matrix chunk")
for(i in 1:nrow(mat_chunks_df)){
  
  #Pulling out a matrix chunk
  ja_sitexspp_fd_vals_ls[[i]] <- ja_mat[mat_chunks_df[i,]$from:mat_chunks_df[i,]$to,] %>%
    #Calculating functional distinctiveness
    distinctiveness(., gow_dist_mat) 
}
toc();beep() #takes ~50 min


# binding all the matrix chunks in the list into a single matrix
ja_sitexspp_fd_vals <- do.call("rbind", ja_sitexspp_fd_vals_ls) 

# save object so you don't have rerun calculation again
# saveRDS(ja_sitexspp_fd_vals_ls,
#         "./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals_ls.rds")

# read in data
# ja_sitexspp_fd_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/breeding_standardized_sitexspp_fd_values.rds")

# create rasters for species local distinctiveness
ja_fdist_rast <- ja_rast

# replace presence values with species' local distinctiveness values for a given site during decemeber-february
values(ja_fdist_rast) <- ja_sitexspp_fd_vals

# test plot
plot(mask(app(ja_fdist_rast, # mask oceans
              mean,
              na.rm = TRUE),
          World))


# december-february local distinctiveness ---------------------------------

# convert spatraster to a matrix of values. order of these must be retained
df_mat <- values(df_rast)

# change nans to zero
df_mat[is.nan(df_mat)] <- 0
# any(is.nan(df_mat)) false

# list to take matrix chunks
df_sitexspp_fd_vals_ls <- list()

# loop through and calculate distinctiveness for each chuck for december-february
tic("Calculating distinctiveness for each matrix chunk")
for(i in 1:nrow(mat_chunks_df)){
  
  # pulling out a matrix chunk
  df_sitexspp_fd_vals_ls[[i]] <- df_mat[mat_chunks_df[i,]$from:mat_chunks_df[i,]$to,] %>%
    #Calculating functional distinctiveness
    distinctiveness(., gow_dist_mat) 
}
toc();beep() # takes about an hour

# binding all the matrix chunks in the list into a single matrix
df_sitexspp_fd_values <- do.call("rbind", df_sitexspp_fd_vals_ls) 

# saving object
# saveRDS(df_sitexspp_fd_values,
#         "./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_values.rds")

# read in data
# df_sitexspp_fd_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_values.rds")

# create rasters for species local distinctiveness 
df_fdist_rast <- df_rast

# replace presence values with species' local distinctiveness values for a given site during decemeber-february
values(df_fdist_rast) <- df_sitexspp_fd_values

# test plot
plot(mask(app(df_fdist_rast, # mask oceans
              mean,
              na.rm = TRUE),
          World))


# species-level global distinctiveness ------------------------------------
# global distinctiveness calculation --------------------------------------

# calculate how globally distinct species are using the entire gower's distance matrix
global_distinctiveness <- distinctiveness_global(gow_dist_mat, 
                                                 di_name = 'global_distinctiveness')

# exploratory statistics of global distinct of values
# hist(global_distinctiveness$global_distinctiveness)
# mean(global_distinctiveness$global_distinctiveness) # 0.119
# range(global_distinctiveness$global_distinctiveness) # 0.083 0.29


# saving the species-level values
# write.csv(global_distinctiveness, row.names = FALSE,
#           "./chapter_1/data/functional_distinctiveness_values/global_distinctiveness_values.csv")

# read in data
# global_distinctiveness <- read.csv("./chapter_1/data/functional_distinctiveness_values/global_distinctiveness_values.csv")


bird_names <- names(ja_rast)

# june-august global functional distinctiveness rasters -------------------

# creating new rasters to override 
ja_global_fdist_rast <- ja_rast


global_distinctiveness_reordered <- global_distinctiveness

#changing the presence absence values to match the global distinctiveness values for each species' raster. 

tic("Creating global distinctiveness rasters for each species")
for (i in 1:nlyr(ja_global_fdist_rast)) {
  
  if(names(ja_global_fdist_rast)[i] ==  global_distinctiveness_reordered[i,1]){
    
    breeding_period_global_distinctiveness_rast[[i]] <- classify(ja_global_fdist_rast[[i]], 
                                                                 cbind(1,
                                                                       global_distinctiveness_reordered[i,2]),
                                                                 filename = paste0("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/global_breed/",
                                                                                   global_distinctiveness_reordered[i,1], "_global_distinct.tif"),
                                                                 overwrite = TRUE)
  }else{
    
    cat("Raster", 
        names(ja_global_fdist_rast)[i], 
        "name did not match - ", 
        "iteration", i, "\n")
  }
  cat("Finished raster iteration", i, "\n")
}
toc()
beep() #takes close to two hours to run

# reading in rasters
ja_global_fdist_rast <- list.files("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/global_breed/", pattern='.tif', all.files= T, full.names= T) %>%
  rast()


# extract values and get site by sp matrix
ja_global_values <- values(ja_global_fdist_rast)

# convert zeros to NAs
ja_global_values[ja_global_values == 0] <- NA

# save outputt
saveRDS(ja_global_values,
        "./chapter_1/data/functional_distinctiveness_values/breed_sitexspp_global_values.rds")

# ja_global_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/breed_sitexspp_global_values.rds")


# december-february global functional distinctiveness rasters -------------

# again, creating new rasters to override 

df_global_fdist_rast <- df_rast


tic("Creating global distinctiveness rasters for each species")
for (i in 1:nlyr(df_global_fdist_rast)) {
  
  if(names(df_global_fdist_rast)[i] ==  global_distinctiveness_reordered[i,1]){
    
    nonbreeding_period_global_distinctiveness_rast[[i]] <- classify(df_global_fdist_rast[[i]], 
                                                                 cbind(1,
                                                                       global_distinctiveness_reordered[i,2]),
                                                                 filename = paste0("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/global_nonbreed/",
                                                                                   global_distinctiveness_reordered[i,1], "_global_distinct.tif"),
                                                                 overwrite = TRUE)
  }else{
    
    cat("Raster", 
        names(df_global_fdist_rast)[i], 
        "name did not match - ", 
        "iteration", i, "\n")
  }
  cat("Finished raster iteration", i, "\n")
}
toc() #takes ~3.5 min
beep()

#load in rasters
df_global_fdist_rast <- list.files("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/global_nonbreed/", pattern='.tif', all.files= T, full.names= T) %>%
  rast()

# extract values and get site x sp matrix
df_global_values <- values(df_global_fdist_rast)

# convert zeros to NAs
df_global_values[df_global_values == 0] <- NA

# save output
# saveRDS(nonbreed_global_values, "./chapter_1/data/functional_distinctiveness_values/nonbreed_sitexspp_global_values.rds")
