
# libraries ---------------------------------------------------------------
# geospatial 
library(terra)
library(tidyterra)
library(sf)
library(tmap)

# analysis
library(spatialreg)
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

# june-august
ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif")

# december-february
df_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif")

# local distinctiveness values
ja_local_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds")

df_local_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds")

ja_ldist_rast <- ja_rast
values(ja_ldist_rast) <- ja_local_fdist

df_ldist_rast <- df_rast
values(df_ldist_rast) <- df_local_fdist


# global distinctiveness values
ja_global_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/breed_sitexspp_global_values.rds")

df_global_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/nonbreed_sitexspp_global_values.rds")

ja_gdist_rast <- ja_rast
values(ja_gdist_rast) <- ja_global_fdist

df_gdist_rast <- df_rast
values(df_gdist_rast) <- df_global_fdist

# read in values
assem_lvl_values <- readRDS("./chapter_1/data/site_x_spp/assem_lvl_values.rds")

# data prep ---------------------------------------------------------------

# create assemblage-level local and global distinctiveness rasters to get spatial weights for SAR regression. 


# local distinctiveness

# calculate average values for each cell
mean_ja_ldist_rast <- app(ja_ldist_rast, 
                     mean, 
                     na.rm = TRUE) %>% 
  terra::mask(World)

# plot check
# plot(mean_ja_ldist_rast)

mean_df_ldist_rast <- app(df_ldist_rast, 
                     mean, 
                     na.rm = TRUE) %>% 
  terra::mask(World)
# plot(mean_df_ldist_rast)

# global distinctiveness
mean_ja_gdist_rast <- app(ja_gdist_rast,
                       mean,
                       na.rm = TRUE) %>%
  terra::mask(World)
# plot(mean_ja_gdist_rast)

mean_df_gdist_rast <- app(df_gdist_rast,
                       mean,
                       na.rm = TRUE) %>%
  terra::mask(World)
# plot(mean_df_gdist_rast)

# SAR model ---------------------------------------------------------------

# preparing data for spatial autocorrelation

# convert raster to a simple feature object to work with the spatial autocorrelation packages

mean_ldist_sf <- c(mean_ja_ldist_rast,
                   mean_df_ldist_rast) %>% 
  as.polygons(values = TRUE,
              aggregate = FALSE,
              round = FALSE,
              na.rm = TRUE,
              crs ='ESPG:4326') %>% 
  st_as_sf() %>% 
  mutate(cell_id = 1:nrow(.))

# create a list of neighbor weights. this will be used in the SAR model. 

ldist_nb_ls <- spdep::poly2nb(mean_ldist_sf) %>%
  spdep::nb2listw(zero.policy = TRUE) 

# select columns needed for assemblage-level local distinctiveness sar analysis and remove na values. this will be used as the input data for the sar model.

ldist_na_free <- assem_lvl_values %>% 
  dplyr::select(lat,
                lat_band,
                lat_group,
                ja_assem_local,
                df_assem_local) %>% 
  na.omit()

# repeat previous for global distinctiveness values
mean_gdist_sf <- c(mean_ja_gdist_rast,
                   mean_df_gdist_rast) %>% 
  as.polygons(values = TRUE,
              aggregate = FALSE,
              round = FALSE,
              na.rm = TRUE,
              crs ='ESPG:4326') %>% 
  st_as_sf() %>% 
  mutate(cell_id = 1:nrow(.))

# create a list of neighbor weights
gdist_nb_ls <- spdep::poly2nb(mean_gdist_sf) %>%
  spdep::nb2listw(zero.policy = TRUE) 

gdist_na_free <- assem_lvl_values %>% 
  dplyr::select(lat,
                lat_band,
                lat_group,
                ja_assem_global,
                df_assem_global) %>% 
  na.omit()

# fit sar models ----------------------------------------------------------

# local distinctiveness ---------------------------------------------------

tic()
local_assm_sar <- errorsarlm(ja_assem_local ~ df_assem_local*lat,
                           data = ldist_na_free,
                           listw = ldist_nb_ls,
                           zero.policy = TRUE,
                           na.action = na.omit)
toc();beep() # takes ~15 min

summary(local_assm_sar)
confint(local_assm_sar)

# create dataframe for prediction 
ldist_dstnct <- ldist_na_free %>% 
  distinct() 

# predicting using the SAR model to see if the patterns differ
ldist_pred <- ldist_na_free %>% 
  distinct() %>% 
  predict(object = local_assm_sar, 
          newdata = .) %>% 
  cbind(ldist_dstnct, .)

# global distinctiveness --------------------------------------------------

tic()
global_assm_sar <- errorsarlm(ja_assem_global ~ df_assem_global*lat,
                             data = gdist_na_free,
                             listw = gdist_nb_ls,
                             zero.policy = TRUE,
                             na.action = na.omit)
toc();beep() # takes ~15 min

summary(global_assm_sar)
confint(global_assm_sar)

# pulling dataframe for prediction from the lm object
gdist_dstnct <- gdist_na_free %>% 
  distinct() 

# predicting using the sar model to see if the patterns differ
gdist_pred <- gdist_na_free %>% 
  distinct() %>% 
  predict(object = global_assm_sar, 
          newdata = .) %>% 
  cbind(gdist_dstnct, .)

# plot --------------------------------------------------------------------

# local distinctiveness sar model
(local_jvd_sar <- ggplot(data = ldist_na_free,
                       aes(y = ja_assem_local,
                           x = df_assem_local,
                           color = lat)) +
  geom_point(alpha = 0.5,
             size = .5) +
  scale_colour_gradient2(low = "#BE3428FF",
                         mid = "#DABD61FF",
                         high = "#3A488AFF",
                         name = "Latitude") +
   geom_abline(slope = 1, 
               intercept = 0,
               linetype = "dashed",
               color = "black") +
  geom_line(data = ldist_pred,
            aes(y = fit,
                group = lat),
            linewidth = .75) +
  xlim(0,0.32) +
  ylim(0,0.3) +
  labs(x = expression(paste("Dec-Feb")),
       y = expression(paste("Jun-Aug")),
       title = 'Assemblage-level local distinctiveness') +
  theme_few() + 
  theme(legend.position = "right",
        axis.title = element_text(size = 11)))


ggsave(plot = local_jvd_sar,
       "./chapter_1/figures/local_jvd_sar.png",
       width = 7, height = 7)


# local distinctiveness sar model
(global_jvd_sar <- ggplot(data = gdist_na_free,
                         aes(y = ja_assem_global,
                             x = df_assem_global,
                             color = lat)) +
    geom_point(alpha = 0.5,
               size = .5) +
    scale_colour_gradient2(low = "#BE3428FF",
                           mid = "#DABD61FF",
                           high = "#3A488AFF",
                           name = "Latitude") +
    geom_abline(slope = 1, 
                intercept = 0,
                linetype = "dashed",
                color = "black") +
    geom_line(data = gdist_pred,
              aes(y = fit,
                  group = lat),
              linewidth = .75) +
    xlim(0.1,0.32) +
    ylim(0.1,0.3) +
    labs(x = expression(paste("Dec-Feb")),
         y = expression(paste("Jun-Aug")),
         title = 'Assemblage-level global distinctiveness') +
    theme_few() + 
    theme(legend.position = "right",
          axis.title = element_text(size = 11)))

ggsave(plot = global_jvd_sar,
       "./chapter_1/figures/global_jvd_sar.png",
       width = 7, height = 7)



# difference --------------------------------------------------------------

# take difference

loc_diff <- mean_ja_ldist_rast - mean_df_ldist_rast

# repeat previous for global distinctiveness values
loc_diff_sf <- loc_diff %>% 
  as.polygons(values = TRUE,
              aggregate = FALSE,
              round = FALSE,
              na.rm = TRUE,
              crs ='ESPG:4326') %>% 
  st_as_sf() %>% 
  mutate(cell_id = 1:nrow(.))

# create a list of neighbor weights
loc_diff_nb_ls <- spdep::poly2nb(loc_diff_sf) %>%
  spdep::nb2listw(zero.policy = TRUE) 

loc_diff_na_free <- assem_lvl_values %>% 
  dplyr::select(lat,
                lat_band,
                lat_group,
                local_diff) %>% 
  na.omit()


tic()
loc_diff_sar <- errorsarlm(local_diff ~ poly(lat,2),
                             data = loc_diff_na_free,
                             listw = loc_diff_nb_ls,
                             zero.policy = TRUE,
                             na.action = na.omit)
toc();beep() # takes ~15 min

summary(loc_diff_sar)
confint(loc_diff_sar)


# pulling dataframe for prediction from the lm object
loc_diff_dstnct <- loc_diff_na_free %>% 
  distinct() 

# predicting using the sar model to see if the patterns differ
loc_diff_pred <- loc_diff_na_free %>% 
  distinct() %>% 
  predict(object = loc_diff_sar, 
          newdata = .) %>% 
  cbind(loc_diff_dstnct, .)





glob_diff <- mean_ja_gdist_rast - mean_df_gdist_rast

# repeat previous for global distinctiveness values
glob_diff_sf <- glob_diff %>% 
  as.polygons(values = TRUE,
              aggregate = FALSE,
              round = FALSE,
              na.rm = TRUE,
              crs ='ESPG:4326') %>% 
  st_as_sf() %>% 
  mutate(cell_id = 1:nrow(.))

# create a list of neighbor weights
glob_diff_nb_ls <- spdep::poly2nb(glob_diff_sf) %>%
  spdep::nb2listw(zero.policy = TRUE) 

glob_diff_na_free <- assem_lvl_values %>% 
  dplyr::select(lat,
                lat_band,
                lat_group,
                global_diff) %>% 
  na.omit()


tic()
glob_diff_sar <- errorsarlm(global_diff ~ poly(lat,2),
                           data = glob_diff_na_free,
                           listw = glob_diff_nb_ls,
                           zero.policy = TRUE,
                           na.action = na.omit)
toc();beep() # takes ~15 min

summary(glob_diff_sar)
confint(glob_diff_sar)


# pulling dataframe for prediction from the lm object
glob_diff_dstnct <- glob_diff_na_free %>% 
  distinct() 

# predicting using the sar model to see if the patterns differ
glob_diff_pred <- glob_diff_na_free %>% 
  distinct() %>% 
  predict(object = glob_diff_sar, 
          newdata = .) %>% 
  cbind(glob_diff_dstnct, .)






# plot --------------------------------------------------------------------

(loc_diff_sar_plot <- ggplot(data = loc_diff_na_free,
                         aes(y = local_diff,
                             x = lat)) +
   geom_point(alpha = 0.5,
              size = 1) +
   geom_line(data = loc_diff_pred,
             aes(y = fit),
             color = "red",
             linewidth = 1) +
   ylim(-.1,.1) +
   labs(y = expression(paste("∆ Assemblage-level distinctiveness")),
        x = expression(paste("Latitude")),
        title = ' ') +
   theme_few() + 
   theme(legend.position = "bottom"))


ggsave(plot = loc_diff_sar_plot,
       "./chapter_1/figures/loc_diff_sar_plot.png",
       width = 7, height = 7)


(glob_diff_sar_plot <- ggplot(data = glob_diff_na_free,
                             aes(y = global_diff,
                                 x = lat)) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_line(data = glob_diff_pred,
              aes(y = fit),
              color = "red",
              linewidth = 1) +
    ylim(-.1,.1) +
    labs(y = expression(paste("∆ Assemblage-level distinctiveness")),
         x = expression(paste("Latitude")),
         title = ' ') +
    theme_few() + 
    theme(legend.position = "bottom"))


ggsave(plot = glob_diff_sar_plot,
       "./chapter_1/figures/glob_diff_sar_plot.png",
       width = 7, height = 7)

# plot together -----------------------------------------------------------
library(ggpubr)

(plot_i <- ggarrange(
  local_jvd_sar,
  global_jvd_sar,
  ncol = 1,
  nrow = 2,
  legend = 'bottom',
  common.legend = TRUE))

(plot_ii <- ggarrange(
  loc_diff_sar_plot,
  glob_diff_sar_plot,
  ncol = 1,
  nrow = 2,
  legend = 'bottom',
  common.legend = TRUE))


(plot_iii <- ggarrange(
  plot_i,
  plot_ii,
  labels = c("A","B"),
  ncol = 2,
  nrow = 1,
  legend = 'bottom',
  common.legend = TRUE))

ggsave(plot = plot_iii,
       "./chapter_1/figures/plot_iii.svg",
       width = 165.15,
       height = 170.65,
       units = "mm")