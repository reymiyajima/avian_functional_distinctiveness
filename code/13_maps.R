# map figures for assemblage-level distinctiveness


# libraries ---------------------------------------------------------------

# geospatial
library(sf)
library(terra)
library(tidyterra)
library(moments)
library(tmap)
library(rnaturalearth)
library(rnaturalearthdata)

# data visualization
library(ggplot2)
library(ggthemes)
library(ggraph)
library(ggpubr)
library(paletteer)
library(reshape2)
library(scales)
library(cowplot)

# data --------------------------------------------------------------------

# used for masking
data('World') 

oceans <- ne_download(scale = 'small',
                      type = 'ocean',
                      category = 'physical')

# generate graticules
graticules <- st_graticule(lon = seq(-180,180, 60),
                           lat = seq(-90,90, 30)) %>%
  vect()

# lat long coordinates
latlon <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")%>% 
  select(longitude,
         latitude)

# rasters containing the presence absence values

# june-august
ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif")

# december-february
df_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif")

# local distinctiveness values
ja_local_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds")

df_local_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds")

ja_fdist_rast <- ja_rast
values(ja_fdist_rast) <- ja_local_fdist

df_fdist_rast <- df_rast
values(df_fdist_rast) <- df_local_fdist

# global distinctiveness values
ja_global_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_global_vals.rds")

df_global_fdist <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_global_vals.rds")

ja_glbl_fdist_rast <- ja_rast
values(ja_glbl_fdist_rast) <- ja_global_fdist

df_glbl_fdist_rast <- df_rast
values(df_glbl_fdist_rast) <- df_global_fdist

# migrant id
migrant_id <- read.csv("./chapter_1/data/migrant_id/migrant_id_final.csv") %>% 
  pull(species)


# stat moment maps --------------------------------------------------------
# local fdist -------------------------------------------------------------

# mean --------------------------------------------------------------------

# jun-aug -----------------------------------------------------------------


# calculate average values for each cell
mean_ja_ldist <- app(ja_fdist_rast, 
                     mean, 
                     na.rm = TRUE)

# inspect the distribtuion of values
hist(terra::mask(mean_ja_ldist,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# breeding map
(mean_ja_ldist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_ja_ldist,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.direction = "horizontal",
          legend.position = "none",
          legend.title.position = "top",
          legend.text.position = "bottom",
          legend.key.height = unit(3.5, "mm"),
          # legend.key.width  = unit(, "mm"),    
          legend.text = element_text(size = 7),
          legend.box.margin = margin(0, 0, 0, 0),
          legend.margin = margin(0, 0, 0, 0),
          strip.text = element_blank())+   
    labs(fill = bquote(FDist[A])) + 
    ggtitle(""))

ggsave(plot = mean_ja_ldist_map,
       "./chapter_1/figures/mean_ja_ldist_map.png",
       width = 7,
       height = 7)


# dec-feb -----------------------------------------------------------------

# calculate average values for each cell
mean_df_ldist <- app(df_fdist_rast, 
                     mean, 
                     na.rm = TRUE)

# inspect distribution of values
hist(terra::mask(mean_df_ldist,World),xaxt='n', xlim=c(0, .35))
axis(side=1, at=seq(0, .35, by=0.01))


(mean_df_ldist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_df_ldist,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(0.1,
                                      0.125,
                                      0.15,
                                      0.175),
                           labels = c("0.10",
                                      "0.125",
                                      "0.15",
                                      "0.175"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_void()+ 
    theme(legend.direction = "horizontal",
          legend.position = "bottom",
          legend.title.position = "top",
          legend.text.position = "bottom",
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 8, hjust = 0.5))+         
    labs(fill = bquote("Assemblage-level local distinctiveness")) + 
    ggtitle(""))


ggsave(plot = mean_df_ldist_map,
       "./chapter_1/figures/mean_df_ldist_map.png",
       width = 5,
       height = 3)

# local difference -------------------------------------------------------
mean_diff_ldist <- mean_ja_ldist - mean_df_ldist

hist(terra::mask(mean_diff_ldist,World))

# difference map
(mean_diff_ldist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_diff_ldist,World)) +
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
    theme_void() + 
    theme(
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.position = "bottom",
      # legend.title = element_text(size = 15),
      # plot.title = element_text(size = 15),
      legend.text.position = "bottom",
      legend.key.size = unit(.75, 'cm'), 
      legend.text = element_text(size = 8, hjust = 0.5))+  
    labs(fill = expression("∆ Assmeblage-level local distinctiveness")) + 
    ggtitle(""))

ggsave(plot = mean_diff_ldist_map,
       "./chapter_1/figures/local_diff_map.png",
       width = 7,
       height = 7)

# side plot ---------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 
ja_lat <- latlon %>% 
  dplyr::select(-longitude) %>% 
  cbind(values(terra::mask(mean_ja_ldist,World))) %>% 
  dplyr::rename(local_ja = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_ja),
                   sd_fdist = sd(local_ja)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)


(lat_ja_plot_loc <- ggplot(ja_lat, 
                       aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = 0.5) +  
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) + 
    scale_y_continuous(breaks = c(0.1, 
                                  0.15, 
                                  0.2),
                       labels = c("0.1",
                                  "0.15", 
                                  "0.2")) +
    coord_flip() +
    labs(x = "Latitude",
         y = " ") +
  theme_few() +
    theme(legend.position = "right",
          axis.text.x  = element_text(size = 6),  
          axis.text.y  = element_text(size = 6),
          axis.title.y = element_text(size = 7)))


ggsave(plot = lat_ja_plot_loc,
       "./chapter_1/figures/lat_ja_plot_loc.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)


# ggsave(plot = lat_ja_plot_loc,
#        "./chapter_1/figures/loc_lat_ja_plot_loc.svg",
#        w = 975,
#        h = 994, 
#        units = "px")


# dec-feb
df_lat <- latlon %>% 
  dplyr::select(-longitude) %>% 
  cbind(values(terra::mask(mean_df_ldist,World))) %>% 
  dplyr::rename(local_df = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_df),
                   sd_fdist = sd(local_df)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)


(lat_df_plot_loc <- ggplot(df_lat, aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = .5) +  
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) +
    scale_y_continuous(breaks = c(0.1, 
                                  0.15, 
                                  0.2),
                       labels = c("0.1",
                                  "0.15", 
                                  "0.2")) +
    coord_flip() +
    labs(x = "Latitude",
         y = " ") +
    # ylim(0.075,.2) +
    theme_few()+
    theme(legend.position = "right",
          axis.text.x  = element_text(size = 6),  
          axis.text.y  = element_text(size = 6),
          axis.title.y = element_text(size = 7)))


ggsave(plot = lat_df_plot_loc,
       "./chapter_1/figures/lat_df_plot_loc.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)
# ggsave(plot = lat_df_plot_loc,
#        "./chapter_1/figures/lat_df_plot_loc.svg",
#        w = 975,
#        h = 994, 
#        units = "px")

###difference###
diff_lat <- latlon %>% 
  dplyr::select(-longitude) %>% 
  cbind(values(terra::mask(mean_diff_ldist,World))) %>% 
  dplyr::rename(local_diff = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_diff),
                   sd_fdist = sd(local_diff)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)

# plot
(lat_diff_plot_loc <- ggplot(diff_lat, aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = .5) +  
    geom_hline(yintercept=0,
               linetype='dashed', 
               col = 'red',
               size = .75)+
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) + 
    coord_flip() +
    labs(x = "Latitude",
         y = " ") +
    ylim(-0.085,.1) +
    theme_few()+
    theme(legend.position = "right",
          axis.text.x  = element_text(size = 6),  
          axis.text.y  = element_text(size = 6),
          axis.title.y = element_text(size = 7)))

ggsave(plot = lat_diff_plot_loc,
       "./chapter_1/figures/lat_diff_plot_loc.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)


# variance ----------------------------------------------------------------


assem_var_ja_local <- app(ja_fdist_rast,
                             var,
                             na.rm = TRUE)

# look at distribution of values
# hist(values(terra::mask(assem_var_ja_local,World)))

# create plot
(assem_var_ja_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_var_ja_local,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           name = "Assemblage variance",
                           na.value = "transparent",
                           limits = c(0, 0.002),
                           breaks = c(0,0.001, 0.002),
                           labels = c("0", "0.001", "0.002"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 10),
          plot.title = element_text(size = 10),
          legend.text.position = "bottom",
          legend.position = 'bottom',
      legend.text = element_text(size = 7,
                                 hjust = 0.5),
      axis.text.x = element_text(size = 6))+  
    labs(fill = expression()) + 
    ggtitle("")+
    ggtitle("Jun-Aug local distinctiveness")) 

ggsave(plot = assem_var_ja_local_map,
       "./chapter_1/figures/assem_var_ja_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


assem_var_df_local <- app(df_fdist_rast,
                          var,
                          na.rm = TRUE)

# look at distribution of values
# hist(values(terra::mask(assem_var_df_local,World)))

(assem_var_df_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_var_df_local,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           name = "Assemblage variance",
                           na.value = "transparent",
                           limits = c(0, 0.002),
                           breaks = c(0,0.001, 0.002),
                           labels = c("0", "0.001", "0.002"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()   +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 10),
          plot.title = element_text(size = 10),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.text = element_text(size = 10, 
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)
    ) +
    labs(fill = expression()) + 
    ggtitle("Dec-Feb local distinctiveness"))


ggsave(plot = assem_var_df_local_map,
       "./chapter_1/figures/assem_var_df_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# plot maps together

# (local_var <- ggarrange(assem_var_ja_local_map,
#                         assem_var_df_local_map,
#                         ncol = 1,
#                         nrow = 2,
#                         legend = "bottom",
#                         common.legend = TRUE))


# ggsave(plot = local_var,
#        "./chapter_1/figures/local_var.pdf",
#        width = 7,
#        height = 7)

# difference
local_var_diff <- assem_var_ja_local - assem_var_df_local
hist(local_var_diff)

(local_var_diff_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(local_var_diff, World)) +
    scale_fill_gradient2(
      name = paste("∆ Assemblage variance"),
      low = "blue", mid = "light grey", high = "red",
      midpoint = 0,# Center the scale at 3
      na.value = 'transparent',
      limit = c(-.002,.002),
      breaks = c(-.002,
                 -.001,
                 0,
                 .001,
                 .002),
      labels = c("-0.002",
                 "-0.001",
                 "0",
                 "0.001",
                 "0.002"),
      oob = scales::squish
    ) + 
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()   +
    theme(
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.title = element_text(size = 10),
      plot.title = element_text(size = 10),
      legend.text.position = "bottom",
      legend.position = 'bottom',
      legend.text = element_text(size = 7,
                                 hjust = 0.5),
      axis.text.x = element_text(size = 6))+  
    labs(fill = expression()) + 
    ggtitle(""))

ggsave(plot = local_var_diff_map,
       "./chapter_1/figures/local_var_diff_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)




# skewness ----------------------------------------------------------------

# jun-aug
assem_skew_ja_local <- app(ja_fdist_rast,
                              moments::skewness,
                              na.rm = TRUE)

hist(values(terra::mask(assem_skew_ja_local,World)))


(assem_skew_ja_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_skew_ja_local,World)) +
    scale_fill_gradient2(
      low = "#0054FFFF", mid = "#F5F5F5FF", high = "#FF5500FF",
      midpoint = 0,# Center the scale at 0
      na.value = 'transparent',
      name = "Assemblage skewness",
      limits = c(-1, 2),
      oob = scales::squish ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression())+ 
    ggtitle("Jun-Aug local distinctiveness"))

ggsave(plot = assem_skew_ja_local_map,
       "./chapter_1/figures/assem_skew_ja_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb

assem_skew_df_local <- app(df_fdist_rast,
                           moments::skewness,
                           na.rm = TRUE)

hist(values(terra::mask(assem_skew_df_local,World)))

(assem_skew_df_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_skew_df_local,World)) +
    scale_fill_gradient2(
      low = "#0054FFFF", mid = "#F5F5F5FF", high = "#FF5500FF",
      limits = c(-1, 2),
      midpoint = 0,# Center the scale at 0
      na.value = 'transparent',
      name = "Assemblage skewness",
      oob = scales::squish
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression())+  
    ggtitle("Dec-Feb local distinctiveness"))


ggsave(plot = assem_skew_df_local_map,
       "./chapter_1/figures/assem_skew_df_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# kurtosis ----------------------------------------------------------------

# jun-aug
assem_kurt_ja_local <- app(ja_fdist_rast,
                           moments::kurtosis,
                           na.rm = TRUE)
# hist of values
hist(terra::mask(assem_kurt_ja_local,World))

# plot

# jun-aug
(assem_kurt_ja_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_kurt_ja_local,
                                       World))  +
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 3,# Center the scale at 3
      na.value = 'transparent',
      name = "Assemblage kurtosis",
      breaks = seq(0, 12, by = 3),
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression()) + 
    ggtitle("Jun-Aug local distinctiveness"))

ggsave(plot = assem_kurt_ja_local_map,
       "./chapter_1/figures/assem_kurt_ja_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb
assem_kurt_df_local <- app(df_fdist_rast,
                           moments::kurtosis,
                           na.rm = TRUE)
# hist of values
hist(terra::mask(assem_kurt_df_local,World))

(assem_kurt_df_local_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_kurt_df_local,World)) +
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 3,# Center the scale at 3
      # limits = c(1, 16),
      na.value = 'transparent',
      name = "Assemblage kurtosis",
      breaks = seq(0, 15, by = 3),
      # oob = scales::squish
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression()) + 
    ggtitle("Dec-Feb local distinctiveness"))

ggsave(plot = assem_kurt_df_local_map,
       "./chapter_1/figures/assem_kurt_df_local_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# global fdist ------------------------------------------------------------

# jun-aug
mean_ja_gdist <- app(ja_glbl_fdist_rast,
                     fun = 'mean',
                     na.rm = TRUE)

# inspect distribution of values
hist(terra::mask(mean_ja_gdist,World),xaxt='n', xlim=c(0.09, .3))
axis(side=1, at=seq(0.09, .3, by=0.01))

(mean_ja_gdist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_ja_gdist,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(0.1,
                                      0.125,
                                      0.15,
                                      0.175),
                           labels = c("0.10",
                                      "0.125",
                                      "0.15",
                                      "0.175"),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE)  +
    theme_void() + 
    theme(legend.direction= "horizontal",
          legend.position = "none",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          legend.text = element_text(size = 10, hjust = 0.5))+   
    labs(fill = bquote(FDist[A])) + 
    ggtitle(""))


# ggsave(plot = mean_ja_gdist_map,
#        "./chapter_1/figures/mean_ja_gdist_map.png", 
#        width = 5,
#        height = 3)



# dec-feb
mean_df_gdist <- app(df_glbl_fdist_rast,
                     fun = 'mean',
                     na.rm = TRUE)

# inspect distribution of values
hist(terra::mask(mean_df_gdist,World)
     ,xaxt='n', xlim=c(0.09, .3))
axis(side=1, at=seq(0.09, .3, by=0.01))


(mean_df_gdist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_df_gdist,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           limits = c(0.08, 0.2),
                           breaks = c(0.1,
                                      0.125,
                                      0.15,
                                      0.175),
                           labels = c("0.10",
                                      "0.125",
                                      "0.15",
                                      "0.175"),
                           oob = scales::squish,
                           direction = 1) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_void()+ 
    theme(legend.direction = "horizontal",
          legend.position = "bottom",
          legend.title.position = "top",
          # legend.title = element_text(size = 15),
          # plot.title = element_text(size = 15),
          legend.text.position = "bottom",
          # legend.position = c(.442, # horizontal
          #                     -.15 # vertical
          # ),
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 8, hjust = 0.5))+         
    labs(fill = bquote("Assemblage-level global distinctiveness")) + 
    ggtitle(""))

# ggsave(plot = mean_df_gdist_map,
#        "./chapter_1/figures/mean_df_gdist_map.png", 
#        width = 8,
#        height = 8)


# global difference -------------------------------------------------------
mean_diff_gdist <- mean_ja_gdist - mean_df_gdist
hist(mean_diff_gdist)

(mean_diff_gdist_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules,
            color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(mean_diff_gdist,World)) +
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
    )  +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_void() + 
    theme(
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.position = "bottom",
      # legend.title = element_text(size = 15),
      # plot.title = element_text(size = 15),
      legend.text.position = "bottom",
      legend.key.size = unit(.75, 'cm'), 
      legend.text = element_text(size = 8, hjust = 0.5))+  
    labs(fill = expression("∆ Assmeblage-level global distinctiveness")) + 
    ggtitle(""))

# ggsave(plot = mean_diff_gdist_map,
#        "./chapter_1/figures/global_diff_map.png",
#        width = 7,
#        height = 7)



# calendar wheels ---------------------------------------------------------

# create calendar wheel

wheel <- data.frame(
  month = factor(1:12, levels = 12:1),
  label = c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")
)

m <- as.numeric(as.character(wheel$month))

ja <- c(6,7,8)
# highlight jun-aug
wheel$highlight <- ifelse(m %in% ja, "hl", "other")   
(ja_wheel <- ggplot(wheel, aes(x = 1, y = 1, fill = highlight, group = month)) +
    geom_col(width = .5, color = "black", linewidth = 0.5, show.legend = FALSE) +
    geom_text(aes(label = label),
              position = position_stack(vjust = 0.5),
              size = 5,              
              fontface = "bold") +
    coord_polar(theta = "y", start = 0) +
    scale_x_continuous(limits = c(0, 1.5)) +
    scale_fill_manual(values = c(other = "white", hl = "#f885a7")) +
    theme_void())

ggsave(plot = ja_wheel,
       "./chapter_1/figures/ja_wheel.svg",
       w = 975,
       h = 994, 
       units = "px")

# highlight dec-feb
df <- c(12,1,2)
wheel$highlight <- ifelse(m %in% df, "hl", "other")   

(df_wheel <- ggplot(wheel, aes(x = 1, y = 1, fill = highlight, group = month)) +
    geom_col(width = .5, color = "black", show.legend = FALSE) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5),
              size = 1.5, fontface = "bold") +
    coord_polar(theta = "y", start = 0) +
    scale_x_continuous(limits = c(0, 1.5)) +
    scale_fill_manual(values = c(other = "white", hl = "#cdf3ff")) +
    theme_void())

ggsave(plot = df_wheel,
       "./chapter_1/figures/df_wheel.svg",
       w = 975,
       h = 994, 
       units = "px")



# side plots --------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 
ja_lat <- latlon %>% 
  dplyr::select(-longitude) %>% 
  ceiling() %>% 
  cbind(values(terra::mask(mean_ja_gdist,World))) %>% 
  dplyr::rename(local_breed = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_breed),
                   sd_fdist = sd(local_breed)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)


(lat_ja_plot <- ggplot(ja_lat, 
                          aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = .5) +  
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) + 
    coord_flip() +           # range of the bottom axis
    scale_y_continuous(breaks = c(0.1, 
                                  0.15, 
                                  0.2),
                       labels = scales::label_number(accuracy = 0.01)) +  
    labs(x = "Latitude",
         y = " ") +
    # ylim(0.05,.2)+
    theme_few()+
theme(legend.position = "right",
axis.text.x  = element_text(size = 6),  
axis.text.y  = element_text(size = 6),
axis.title.y = element_text(size = 7)))



ggsave(plot = lat_ja_plot,
       "./chapter_1/figures/lat_ja_plot.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)

# ggsave(plot = lat_ja_plot,
#        "./chapter_1/figures/lat_ja_plot.svg",
#        w = 975,
#        h = 994, 
#        units = "px")


# dec-feb
df_lat <- latlon %>% 
  dplyr::select(-longitude) %>% 
  ceiling() %>% 
  cbind(values(terra::mask(mean_df_gdist,World))) %>% 
  dplyr::rename(local_df = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_df),
                   sd_fdist = sd(local_df)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)


(lat_df_plot <- ggplot(df_lat, aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = .5) +  
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) + 
    coord_flip() +           
    scale_y_continuous(breaks = c(0.1, 
                                  0.15, 
                                  0.2),
                       labels = scales::label_number(accuracy = 0.01)) +  
    labs(x = "Latitude",
         y = " ") +
    theme_few() +
  theme(legend.position = "right",
        axis.text.x  = element_text(size = 6),  
        axis.text.y  = element_text(size = 6),
        axis.title.y = element_text(size = 7)))


ggsave(plot = lat_df_plot,
       "./chapter_1/figures/lat_df_plot.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)


# ggsave(plot = lat_df_plot,
#        "./chapter_1/figures/lat_df_plot.svg",
#        w = 975,
#        h = 994, 
#        units = "px")


lat_globdiff <- latlon %>% 
  dplyr::select(-longitude) %>% 
  ceiling() %>% 
  cbind(values(terra::mask(mean_diff_gdist,World))) %>% 
  dplyr::rename(local_diff = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist = mean(local_diff),
                   sd_fdist = sd(local_diff)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist - sd_fdist,  
    Upper_PI = mean_fdist + sd_fdist)

# plot
(lat_gdiff_plot <- ggplot(lat_globdiff, aes(x = latitude)) +
    geom_line(aes(y = mean_fdist), 
              color = "black",
              size = .5) +  
    geom_hline(yintercept=0,
               linetype='dashed', 
               col = 'red',
               size = .75)+
    geom_ribbon(aes(y = mean_fdist, 
                    ymin = mean_fdist - sd_fdist, 
                    ymax = mean_fdist + sd_fdist), 
                alpha = .2) + 
    coord_flip() +           
    scale_y_continuous(breaks = c( -0.04,
                                  -0.02, 
                                  0,
                                  0.02),
                       labels = scales::label_number(accuracy = 0.01)) +  
    labs(x = "Latitude",
         y = " ") +
    theme_few() +
    theme(legend.position = "right",
          axis.text.x  = element_text(size = 6),  
          axis.text.y  = element_text(size = 6),
          axis.title.y = element_text(size = 7)))

ggsave(plot = lat_gdiff_plot,
       "./chapter_1/figures/lat_gdiff_plot.svg",
       width = 30,
       height = 45,
       units = "mm",
       dpi = 300)



# plot together -----------------------------------------------------------

(maps_plot <- (( mean_ja_ldist_map / mean_df_ldist_map / mean_diff_ldist_map) |
   (mean_ja_gdist_map / mean_df_gdist_map / mean_diff_gdist_map)) &
  theme(plot.margin = margin(0, 0, 0, 0)))
# (maps_plot <- wrap_plots(
#   # row 1: ja
#   lat_ja_plot_loc,   mean_ja_ldist_map,   lat_ja_plot,   mean_ja_gdist_map,
#   # row 2: df
#   lat_df_plot_loc,   mean_df_ldist_map,   lat_df_plot,   mean_df_gdist_map,
#   # row 3: diff
#   lat_diff_plot_loc, mean_diff_ldist_map, lat_diff_plot, mean_diff_gdist_map,
#   ncol = 4,
#   byrow = TRUE,
#   widths = c(1, 3, 1, 3)   # side plots narrow, maps wide
# ) &
#   theme(plot.margin = margin(0, 0, 0, 0)))

ggsave(plot = maps_plot,
       "./chapter_1/figures/maps_plot.svg",
       width = 10,
       height = 7)


# variance ----------------------------------------------------------------

# jun-aug
assem_var_ja_global <- app(ja_glbl_fdist_rast,
                              var,
                              na.rm = TRUE)

# plot distribution of values
hist(values(terra::mask(assem_var_ja_global,World)),xaxt='n', xlim=c(0, .01))
axis(side=1, at=seq(0, .01, by=0.001))

(assem_var_ja_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_var_ja_global,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           name = "Assemblage variance",
                           na.value = "transparent",
                           limits = c(0, 0.004),
                           breaks = c(0,0.002,0.004),
                           labels = c(0,0.002,0.004),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 10),
          plot.title = element_text(size = 10),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.text = element_text(size = 10,
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)
    ) +
    labs(fill = expression()) + 
    ggtitle("Jun-Aug global distinctiveness")) 

ggsave(plot = assem_var_ja_global_map,
       "./chapter_1/figures/assem_var_ja_global_map.pdf",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb
assem_var_df_global <- app(df_glbl_fdist_rast,
                           var,
                           na.rm = TRUE)

# plot distribution of values
# hist(values(mask(assem_var_df_global,World)),xaxt='n', xlim=c(0, 0.010))
# axis(side=1, at=seq(0, 0.010, by=0.001))

(assem_var_df_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_var_df_global,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           name = "Assemblage variance",
                           na.value = "transparent",
                           limits = c(0, 0.004),
                           breaks = c(0,0.002,0.004),
                           labels = c(0,0.002,0.004),
                           oob = scales::squish) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 10),
          plot.title = element_text(size = 10),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.text = element_text(size = 10,
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)
    ) +
    labs(fill = expression()) + 
    ggtitle("Dec-Feb global distinctiveness"))  

ggsave(plot = assem_var_df_global_map,
       "./chapter_1/figures/assem_var_df_global_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)

# difference
global_var_diff <- assem_var_ja_global - assem_var_df_global
hist(global_var_diff)

(global_var_diff_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(global_var_diff, World)) +
    scale_fill_gradient2(
      name = paste("∆ Assemblage variance"),
      low = "blue", mid = "light grey", high = "red",
      midpoint = 0,# Center the scale at 3
      na.value = 'transparent',
      limit = c(-.002,.002),
      breaks = c(-.002,
                 -.001,
                 0,
                 .001,
                 .002),
      labels = c("-0.002",
                 "-0.001",
                 "0",
                 "0.001",
                 "0.002"),
      oob = scales::squish
    ) + 
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.title = element_text(size = 10),
      plot.title = element_text(size = 10),
      legend.text.position = "bottom",
      legend.position = 'bottom',
      legend.text = element_text(size = 7,
                                 hjust = 0.5),
      axis.text.x = element_text(size = 6))+  
    labs(fill = expression()) + 
    ggtitle(""))

ggsave(plot = global_var_diff_map,
       "./chapter_1/figures/global_var_diff_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# plot together
(local_var <- ggarrange(assem_var_ja_local_map,
                        assem_var_df_local_map,
                        local_var_diff_map,
                        ncol = 1,
                        nrow = 3,
                        legend = "bottom",
                        common.legend = FALSE))
# ggsave(plot = local_var,
#        "./chapter_1/figures/local_var.svg",
#        width = 90,
#        height = 150,     
#        units = "mm")
# 
# 
# 
# (global_var <- ggarrange(assem_var_ja_global_map,
#                          assem_var_df_global_map,
#                          global_var_diff_map,
#                         ncol = 1,
#                         nrow = 3,
#                         legend = "bottom",
#                         common.legend = FALSE))
# 
# ggsave(plot = global_var,
#        "./chapter_1/figures/global_var.svg",
#        width = 90,
#        height = 150,     
#        units = "mm")




# skewness ----------------------------------------------------------------


# jun-aug
assem_skew_ja_global <- app(ja_glbl_fdist_rast,
                               moments::skewness,
                               na.rm = TRUE)

hist(values(terra::mask(assem_skew_breed_global,World)))

(assem_skew_ja_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_skew_ja_global,World)) +
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 0,# Center the scale at 0
      limits = c(-1, 2),
      oob = scales::squish,
      na.value = 'transparent',
      name = "Assemblage skewness"
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12,
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression())+
    ggtitle("Jun-Aug global distinctiveness"))


ggsave(plot = assem_skew_ja_global_map,
       "./chapter_1/figures/assem_skew_ja_global_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb
assem_skew_df_global <- app(df_glbl_fdist_rast,
                            moments::skewness,
                            na.rm = TRUE)

hist(values(terra::mask(df_glbl_fdist_rast,World)))

(assem_skew_df_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_skew_df_global,World)) +
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 0,# Center the scale at 0
      limits = c(-1, 2),
      oob = scales::squish,
      na.value = 'transparent',
      name = "Assemblage skewness"
    ) +
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'),
          legend.text = element_text(size = 12,
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression())+
    ggtitle("Dec-Feb global distinctiveness"))


ggsave(plot = assem_skew_df_global_map,
       "./chapter_1/figures/assem_skew_df_global_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# kurtosis ----------------------------------------------------------------

# jun-aug
assem_kurt_ja_global <- app(ja_glbl_fdist_rast,
                            moments::kurtosis,
                            na.rm = TRUE)

# hist of values
hist(terra::mask(assem_kurt_ja_global,World))


# plot

# june-aug
(assem_kurt_ja_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_kurt_ja_global,World))  +
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 3,# Center the scale at 3
      na.value = 'transparent',
      name = "Assemblage kurtosis",
      breaks = seq(0, 13, by = 3)
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression()) + 
    ggtitle("Jun-Aug global distinctiveness"))

ggsave(plot = assem_kurt_ja_global_map,
       "./chapter_1/figures/assem_kurt_ja_global_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# dec-feb
assem_kurt_df_global <- app(df_glbl_fdist_rast,
                            moments::kurtosis,
                            na.rm = TRUE)

# hist of values
hist(terra::mask(assem_kurt_df_global,World))


(assem_kurt_df_global_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = 'white') +
    geom_sf(data = graticules, color = '#C2C2C2') +
    geom_spatraster(data = terra::mask(assem_kurt_df_global,
                                World)) + 
    scale_fill_gradient2(
      low = "#0054FFFF", 
      mid = "#F5F5F5FF",
      high = "#FF5500FF",
      midpoint = 3,# Center the scale at 3
      na.value = 'transparent',
      name = "Assemblage kurtosis",
      breaks = seq(0, 13, by = 3)
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  +
    theme(legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = 12),
          plot.title = element_text(size = 12),
          legend.text.position = "bottom",
          legend.position = 'bottom',
          legend.key.size = unit(.75, 'cm'), 
          legend.text = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(size = 6)) +
    labs(fill = expression()) + 
    ggtitle("Dec-Feb global distinctiveness"))


ggsave(plot = assem_kurt_df_global_map,
       "./chapter_1/figures/assem_kurt_df_global_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)


# skew density plot -------------------------------------------------------


left <- rbeta(50000000,5,2)
right <- rbeta(50000000,2,5)
cent <- rbeta(50000000,5,5)

df <- data.frame('Positive Skew' = right,
                 'No Skew' = cent,
                 'Negative Skew' = left) %>% 
  na.omit() %>% 
  melt()

(skew <- ggplot(df, aes(x = value,
                        fill = variable)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c("#FF5500FF", 
                                 "#F5F5F5FF",
                                 "#0054FFFF")) +
    theme_few() +
    labs(y = ' ',
         x = ' ') +
    theme(axis.ticks = element_blank()))

ggsave(plot = skew,
       "./chapter_1/figures/skew.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)

# kurtosis density -------------------------------------------------------

meso <- rnorm(1000000, mean = 3, sd = .5)
platy <- rnorm(1000000, mean = 3, sd = 1)
lepto <- rnorm(1000000, mean = 3, sd = 0)

df <- data.frame('leptokurtic' = lepto,
                 'mesokurtic' = meso,
                 'platykurtic' = platy) %>% 
  na.omit() %>% 
  melt()

(kurt <- ggplot(df, aes(x = value,
                        fill = variable)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c("#FF5500FF", 
                                 "#F5F5F5FF",
                                 "#0054FFFF")) +
    scale_x_continuous(name=" ", 
                       limits=c(-1, 7.5))+
    theme_few() +
    labs(y = ' ',
         x = ' ') +
    theme(legend.title = element_blank()))

ggsave(plot = kurt,
       "./chapter_1/figures/kurt.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# migrant only local fdist maps -------------------------------------------
# jun-aug -----------------------------------------------------------------

# subset raster stack to only have migrants

# id migrants in the raster stack
migs <- intersect(migrant_id,
                  names(ja_rast))

ja_ldist_mig_rst <- ja_fdist_rast[[migs]]

# take cell average
mean_ja_ldist_mig <- app(ja_ldist_mig_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_ja_ldist_mig,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_ja_ldist_mig_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_ja_ldist_mig,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    labs(fill = expression(paste("Jun-Aug FDist" [A]))) + 
    ggtitle(expression(paste("Jun-Aug")))  +
    theme(legend.direction= "horizontal",
          legend.position = "none",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 20),
          # legend.key.size = unit(1, 'cm'), 
          legend.text = element_text(size = 10, 
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)))

ggsave(plot = mean_ja_ldist_mig_map,
       "./chapter_1/figures/mean_ja_ldist_mig_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# dec-feb -----------------------------------------------------------------

# subset raster stack to only have migrants

df_ldist_mig_rst <- df_fdist_rast[[migs]]

# take cell average
mean_df_ldist_mig <- app(df_ldist_mig_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_df_ldist_mig,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_df_ldist_mig_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_df_ldist_mig,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.direction= "horizontal",
          legend.position = "bottom",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6)) +   
    labs(fill = expression(paste("Migrant assemblage-level local distinctiveness"))) + 
    ggtitle("Dec-Feb"))



ggsave(plot = mean_df_ldist_mig_map,
       "./chapter_1/figures/mean_df_ldist_mig_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)




# resident only local fdist maps ------------------------------------------
# jun-aug -----------------------------------------------------------------

# subset raster stack to only have residents

# id residents in the raster stack
res <- setdiff(names(ja_rast),
                migrant_id)

# subset rasters
ja_ldist_res_rst <- ja_fdist_rast[[res]]

# take cell average
mean_ja_ldist_res <- app(ja_ldist_res_rst, 
                         mean,
                         na.rm = TRUE)
plot(terra::mask(mean_ja_ldist_res,World))
# inspect the distribution of values
hist(terra::mask(mean_ja_ldist_res,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_ja_ldist_res_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_ja_ldist_res,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    labs(fill = expression(paste("Resident local FDist" [A]))) + 
    ggtitle(expression(paste("Jun-Aug"))) + 
    theme(legend.direction= "horizontal",
          legend.position = "none",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6)))


ggsave(plot = mean_ja_ldist_res_map,
       "./chapter_1/figures/mean_ja_ldist_res_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)

# dec-feb -----------------------------------------------------------------

# subset raster stack to only have residents

df_ldist_res_rst <- df_fdist_rast[[res]]

# take cell average
mean_df_ldist_res <- app(df_ldist_res_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_df_ldist_res,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_df_ldist_res_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_df_ldist_res,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.2),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    theme(legend.direction= "horizontal",
          legend.position = "bottom",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'),
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6))+  
    labs(fill = expression(paste("Resident assemblage-level local distinctiveness"))) + 
    ggtitle("Dec-Feb"))


ggsave(plot = mean_df_ldist_res_map,
       "./chapter_1/figures/mean_df_ldist_res_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)




# migrant side plot values ------------------------------------------------
# jun-aug -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

ja_lat_mig <- latlon %>% 
  dplyr::select(-longitude) %>% 
  ceiling() %>% 
  cbind(values(mask(mean_ja_ldist_mig,World))) %>% 
  dplyr::rename(ja_local_mig = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_mig = mean(ja_local_mig),
                   sd_fdist_mig = sd(ja_local_mig)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist_mig - sd_fdist_mig,  
    Upper_PI = mean_fdist_mig + sd_fdist_mig)

# dec-feb -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

df_lat_mig <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_df_ldist_mig,World))) %>% 
  dplyr::rename(df_local_mig = 'mean') %>%
  # group by 10-degree latitude intervals 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_mig = mean(df_local_mig),
                   sd_fdist_mig = sd(df_local_mig)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_mig = mean_fdist_mig - sd_fdist_mig,  
    upper_pi_mig = mean_fdist_mig + sd_fdist_mig)











# resident side plot values -----------------------------------------------
# jun-aug -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

ja_lat_res <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_ja_ldist_res,World))) %>% 
  dplyr::rename(ja_local_res = 'mean') %>%
  # group by latitude 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_res = mean(ja_local_res),
                   sd_fdist_res = sd(ja_local_res)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_res = mean_fdist_res - sd_fdist_res,  
    upper_pi_res = mean_fdist_res + sd_fdist_res)


# dec-feb -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

df_lat_res <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_df_ldist_res,World))) %>% 
  dplyr::rename(df_local_res = 'mean') %>%
  # group by 10-degree latitude intervals 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_res = mean(df_local_res),
                   sd_fdist_res = sd(df_local_res)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_res = mean_fdist_res - sd_fdist_res,  
    upper_pi_res = mean_fdist_res + sd_fdist_res)




# side plots --------------------------------------------------------------
# jun-aug -----------------------------------------------------------------

(local_lat_side_ja <- ggplot(ja_lat_mig, 
                           aes(x = latitude)) +
   geom_line(aes(y = mean_fdist_mig), 
             color = "#fccc43",
             size = 1) +  
   # geom_ribbon(aes(y = mean_fdist_mig, 
   #                 ymin = mean_fdist_mig - sd_fdist_mig, 
   #                 ymax = mean_fdist_mig + sd_fdist_mig), 
   #             fill = "#fccc43",
   #             alpha = .2) + 
   geom_line(data = ja_lat_res,
             aes(y = mean_fdist_res), 
             color = "#e1341d",
             size = 1) +  
   # geom_ribbon(data = ja_lat_res,
   #             aes(y = mean_fdist_res, 
   #                 ymin = mean_fdist_res - sd_fdist_res, 
   #                 ymax = mean_fdist_res + sd_fdist_res), 
   #             fill = "#e1341d",
   #             alpha = .2) + 
   coord_flip() +
   theme(legend.position = "right") +
   labs(x = "Latitude",
        y = expression(paste("FDist" [A]))) +
   ylim(0.09,
        0.2)+
   theme_few())


# dec-feb -----------------------------------------------------------------

(local_lat_side_df <- ggplot(df_lat_mig, 
                             aes(x = latitude)) +
    geom_line(aes(y = mean_fdist_mig), 
              color = "#fccc43",
              size = 1) +  
    # geom_ribbon(aes(y = mean_fdist_mig,
    #                 ymin = mean_fdist_mig - sd_fdist_mig,
    #                 ymax = mean_fdist_mig + sd_fdist_mig),
    #             fill = "#fccc43",
    #             alpha = .2) +
    geom_line(data = df_lat_res,
              aes(y = mean_fdist_res), 
              color = "#e1341d",
              size = 1) +  
    # geom_ribbon(data = df_lat_res,
    #             aes(y = mean_fdist_res, 
    #                 ymin = mean_fdist_res - sd_fdist_res, 
    #                 ymax = mean_fdist_res + sd_fdist_res), 
    #             fill = "#e1341d",
    #             alpha = .2) + 
    coord_flip() +
    theme(legend.position = "right") +
    labs(x = "Latitude",
         y = expression(paste("FDist" [A]))) +
    ylim(0.05,.2)+
    theme_few())



# plot together -----------------------------------------------------------

(mig_res_local_map <- plot_grid(
  mean_ja_ldist_mig_map,
  mean_ja_ldist_res_map,
  mean_df_ldist_mig_map,
  mean_df_ldist_res_map,
  ncol = 2,
  nrow = 2,
  rel_widths  = c(1, 1),
  rel_heights = c(1, 1),
  align = "hv",
  axis  = "tblr",
  label_size = 20
))

ggsave(plot = mig_res_local_map,
       "./chapter_1/figures/mig_res_local_map.png",
       width = 15,
       height = 10,
       units = 'in')




# global fdist ------------------------------------------------------------
# migrant only global fdist maps ------------------------------------------
# jun-aug -----------------------------------------------------------------

# subset raster stack to only have migrants

# id migrants in the raster stack
ja_gdist_mig_rst <- ja_glbl_fdist_rast[[migs]]

# take cell average
mean_ja_gdist_mig <- app(ja_gdist_mig_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_ja_gdist_mig,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_ja_gdist_mig_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_ja_gdist_mig,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.22),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal() + 
    ggtitle(expression(paste("Jun-Aug")))  +
    labs(fill = expression(paste("Migrant global FDist" [A]))) +
    theme(legend.direction= "horizontal",
          legend.position = "none",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 20),
          # legend.key.size = unit(1, 'cm'), 
          legend.text = element_text(size = 10, 
                                     hjust = 0.5),
          axis.text.x = element_text(size = 6)))

ggsave(plot = mean_ja_gdist_mig_map,
       "./chapter_1/figures/mean_ja_gdist_mig_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# dec-feb -----------------------------------------------------------------

# subset raster stack to only have migrants

df_gdist_mig_rst <- df_glbl_fdist_rast[[migs]]

# take cell average
mean_df_gdist_mig <- app(df_gdist_mig_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_df_gdist_mig,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_df_gdist_mig_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_df_gdist_mig,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.22),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  + 
    theme(legend.direction= "horizontal",
          legend.position = "bottom",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6)) +   
    labs(fill = expression(paste("Migrant assemblage-level global distinctiveness"))) + 
    ggtitle("Dec-Feb"))

ggsave(plot = mean_df_gdist_mig_map,
       "./chapter_1/figures/mean_df_gdist_mig_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)





# resident only global fdist maps -----------------------------------------
# jun-aug -----------------------------------------------------------------

# subset raster stack to only have residents

# subset rasters
ja_gdist_res_rst <- ja_glbl_fdist_rast[[res]]

# take cell average
mean_ja_gdist_res <- app(ja_gdist_res_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_ja_gdist_res,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just residents
(mean_ja_gdist_res_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_ja_gdist_res,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.22),
                           # breaks = c(
                           #   0.05,
                           #   0.1,
                           #   0.15,
                           #   0.2,
                           #   0.25),
                           # labels = c(
                           #   "0.05",
                           #   "0.1",
                           #   "0.15",
                           #   "0.2",
                           #   "0.25"),
                           # oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  + 
    theme(legend.direction= "horizontal",
          legend.position = "none",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6)) +   
    labs(fill = expression(paste("Resident assemblage-level global distinctiveness"))) + 
    ggtitle("Jun-Aug"))

ggsave(plot = mean_ja_gdist_res_map,
       "./chapter_1/figures/mean_ja_gdist_res_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)





# dec-feb -----------------------------------------------------------------

# subset raster stack to only have residents

df_gdist_res_rst <- df_glbl_fdist_rast[[res]]

# take cell average
mean_df_gdist_res <- app(df_gdist_res_rst, 
                         mean,
                         na.rm = TRUE)

# inspect the distribution of values
hist(terra::mask(mean_df_gdist_res,World),xaxt='n', xlim=c(0, .3))
axis(side=1, at=seq(0, .3, by=0.01))

# jun-aug map for just migrants
(mean_df_gdist_res_map <- ggplot() +
    geom_sf(data = World, fill = 'white') +
    geom_sf(data = oceans, fill = '#f7f7f7') +
    geom_sf(data = graticules, color = 'black') +
    geom_spatraster(data = terra::mask(mean_df_gdist_res,World)) +
    scale_fill_paletteer_c("viridis::turbo",
                           na.value = "transparent",
                           direction = 1,
                           limits = c(0.08, 0.22),
                           breaks = c(
                             0.05,
                             0.1,
                             0.15,
                             0.2,
                             0.25),
                           labels = c(
                             "0.05",
                             "0.1",
                             "0.15",
                             "0.2",
                             "0.25"),
                           oob = scales::squish
    )+
    coord_sf(crs = st_crs("+proj=robin"),
             expand = FALSE) +
    theme_minimal()  + 
    theme(legend.direction= "horizontal",
          legend.position = "bottom",
          # legend.position = c(0.47,-0.05),
          legend.title = element_text(size = 13),
          legend.key.size = unit(1, 'cm'), 
          # legend.text = element_text(size = 10, 
          #                            hjust = 0.5),
          legend.title.position = "top",
          axis.text.x = element_text(size = 6)) +   
    labs(fill = expression(paste("Resident assemblage-level global distinctiveness"))) + 
    ggtitle("Dec-Feb"))

ggsave(plot = mean_df_gdist_res_map,
       "./chapter_1/figures/mean_df_gdist_res_map.svg",
       width = 4.25,
       height = 3.5602,
       dpi = 300)



# migrant side plot values ------------------------------------------------
# jun-aug -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

ja_lat_mig <- latlon %>% 
  dplyr::select(-longitude) %>% 
  ceiling() %>% 
  cbind(values(mask(mean_ja_gdist_mig,World))) %>% 
  dplyr::rename(ja_global_mig = 'mean') %>%
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_mig = mean(ja_global_mig),
                   sd_fdist_mig = sd(ja_global_mig)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    Lower_PI = mean_fdist_mig - sd_fdist_mig,  
    Upper_PI = mean_fdist_mig + sd_fdist_mig)

# dec-feb -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

df_lat_mig <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_df_gdist_mig,World))) %>% 
  dplyr::rename(df_global_mig = 'mean') %>%
  # group by 10-degree latitude intervals 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_mig = mean(df_global_mig),
                   sd_fdist_mig = sd(df_global_mig)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_mig = mean_fdist_mig - sd_fdist_mig,  
    upper_pi_mig = mean_fdist_mig + sd_fdist_mig)



# resident side plot values -----------------------------------------------
# jun-aug -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

ja_lat_res <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_ja_gdist_res,World))) %>% 
  dplyr::rename(ja_global_res = 'mean') %>%
  # group by latitude 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_res = mean(ja_global_res),
                   sd_fdist_res = sd(ja_global_res)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_res = mean_fdist_res - sd_fdist_res,  
    upper_pi_res = mean_fdist_res + sd_fdist_res)


# dec-feb -----------------------------------------------------------------

# latitude side plots display mean (solid line) and standard deviation (shaded envelope) of local distinct and its relative prediction interval in 10-degree intervals 

df_lat_res <- latlon %>% 
  # select latitude
  dplyr::select(-longitude) %>% 
  # bind on assemblage-level resident values
  cbind(values(mask(mean_df_gdist_res,World))) %>% 
  dplyr::rename(df_global_res = 'mean') %>%
  # group by 10-degree latitude intervals 
  dplyr::group_by(latitude) %>% 
  na.omit() %>% 
  dplyr::summarise(mean_fdist_res = mean(df_global_res),
                   sd_fdist_res = sd(df_global_res)) %>% 
  dplyr::ungroup() %>% 
  mutate(
    lower_pi_res = mean_fdist_res - sd_fdist_res,  
    upper_pi_res = mean_fdist_res + sd_fdist_res)




# side plots --------------------------------------------------------------
# jun-aug -----------------------------------------------------------------

(global_lat_side_ja <- ggplot(ja_lat_mig, 
                             aes(x = latitude)) +
   geom_line(aes(y = mean_fdist_mig), 
             color = "#fccc43",
             size = 1) +  
   # geom_ribbon(aes(y = mean_fdist_mig, 
   #                 ymin = mean_fdist_mig - sd_fdist_mig, 
   #                 ymax = mean_fdist_mig + sd_fdist_mig), 
   #             fill = "#fccc43",
   #             alpha = .2) + 
   geom_line(data = ja_lat_res,
             aes(y = mean_fdist_res), 
             color = "#e1341d",
             size = 1) +  
   # geom_ribbon(data = ja_lat_res,
   #             aes(y = mean_fdist_res, 
   #                 ymin = mean_fdist_res - sd_fdist_res, 
   #                 ymax = mean_fdist_res + sd_fdist_res), 
   #             fill = "#e1341d",
   #             alpha = .2) + 
   coord_flip() +
   theme(legend.position = "right") +
   labs(x = "Latitude",
        y = expression(paste("FDist" [A]))) +
   ylim(0.09,
        0.2)+
   theme_few())


# dec-feb -----------------------------------------------------------------

(global_lat_side_df <- ggplot(df_lat_mig, 
                             aes(x = latitude)) +
   geom_line(aes(y = mean_fdist_mig), 
             color = "#fccc43",
             size = 1) +  
   # geom_ribbon(aes(y = mean_fdist_mig,
   #                 ymin = mean_fdist_mig - sd_fdist_mig,
   #                 ymax = mean_fdist_mig + sd_fdist_mig),
   #             fill = "#fccc43",
   #             alpha = .2) +
   geom_line(data = df_lat_res,
             aes(y = mean_fdist_res), 
             color = "#e1341d",
             size = 1) +  
   # geom_ribbon(data = df_lat_res,
   #             aes(y = mean_fdist_res, 
   #                 ymin = mean_fdist_res - sd_fdist_res, 
   #                 ymax = mean_fdist_res + sd_fdist_res), 
   #             fill = "#e1341d",
   #             alpha = .2) + 
   coord_flip() +
   theme(legend.position = "right") +
   labs(x = "Latitude",
        y = expression(paste("FDist" [A]))) +
   ylim(0.05,.2)+
   theme_few())


# plot together -----------------------------------------------------------

(mig_res_global_map <- plot_grid(
  # global_lat_side_ja, 
  mean_ja_gdist_mig_map,
  mean_ja_gdist_res_map,
  # global_lat_side_df, 
  mean_df_gdist_mig_map,
  mean_df_gdist_res_map,
  ncol = 2,
  nrow = 2,
  rel_widths  = c(1, 1),
  rel_heights = c(1, 1),
  align = "hv",
  axis  = "tblr",
  label_size = 20))

ggsave(plot = mig_res_global_map,
       "./chapter_1/figures/mig_res_global_map.png",
       width = 15,
       height = 10,
       units = 'in')
