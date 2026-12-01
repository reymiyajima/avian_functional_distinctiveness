
# this script contains code for species- and assemblage-level regression analysis. 


# libraries ---------------------------------------------------------------

# data manipulation
library(dplyr)
library(tidyverse)
library(broom)
library(knitr)

# geospatial
library(terra)
library(tmap)

# modeling and stats
library(glmmTMB)
library(DHARMa)
library(performance)
library(marginaleffects)
library(moments)

# visualiztion
library(ggplot2)
library(ggeffects)
library(ggpubr)
library(ggthemes)
library(plotly)
library(paletteer)
library(ggExtra)
library(gridExtra)
library(patchwork)

# misc
library(tictoc)
library(beepr)
library(ape)
library(kableExtra)

# data --------------------------------------------------------------------

# geospatial data

# for masking oceans
world <- data('World') # from tmap

# lat long coord
latlong <- read.csv("./chapter_1/data/output/species_breeding_distributions.csv")%>% 
  select(longitude,
         latitude)

# rasters containing the presence absence values
ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif")

df_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/df_standardized_rasters_final.tif")

# site x distinctiveness values matrix

# local
fdist_ja_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds")

fdist_df_values <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds")

# global
ja_global_distinct <- readRDS("./chapter_1/data/functional_distinctiveness_values/breed_sitexspp_global_values.rds")

df_global_distinct <- readRDS("./chapter_1/data/functional_distinctiveness_values/nonbreed_sitexspp_global_values.rds")

# migrant id
migrant_id <- read.csv("./chapter_1/data/migrant_id/migrant_id_final.csv") %>% 
  pull(species)

# species global distinct
sp_glob_distinct <- read.csv("./chapter_1/data/functional_distinctiveness_values/global_distinctiveness_values.csv")

# species centroids
sp_cent_df <- readRDS('./chapter_1/data/sp_cent_df.rds')

# species-level data prep -------------------------------------------------

# modeling species local June-August values against December-February values with migratory status as an interaction term

# Using the site by species matrix with species' local values, calculate a species average local distinct by taking the average of a column

# tic() # takes 22 seconds
# ave_spld_ja <- apply(fdist_ja_values,
#                      2,
#                      mean,
#                      na.rm = TRUE)
# ave_spld_df <- apply(fdist_df_values,
#                      2,
#                      mean,
#                      na.rm = TRUE)
# toc()
# 
# # create a single dataframe with all species-level values and identify migrants and residents
# sp_lvl_values <- cbind(ave_spld_ja,
#                        ave_spld_df,
#                        sp_glob_distinct$global_distinctiveness) %>%
#   as.data.frame() %>%
#   rownames_to_column("species") %>%
#   mutate(
#     # create column that delineates migrants
#     migrant = as.factor(ifelse(species %in% migrant_id, 
#                                     "migrant",
#                                     "resident")),
#          local_di = rowMeans(select(.,ave_spld_ja, # average species jun-aug & dec-feb values and store values in a new column
#                                     ave_spld_df),
#                              na.rm = TRUE)) %>%
#   rename(jun_aug = ave_spld_ja,
#          dec_feb = ave_spld_df,
#          global_di = V3) # renames columns

# species-level analysis --------------------------------------------------
# local -------------------------------------------------------------------

# check the distribution of the raw data
hist(sp_lvl_values$ja_fdist) # this a slightly right skewed distribution, but otherwise is normal

# # check it for migrants and residents seperately
# migs <- sp_lvl_values %>% 
#   dplyr::filter(migrant == "migrant")
# hist(migs$jun_aug) # normal 
# 
# res <- sp_lvl_values %>% 
#   dplyr::filter(migrant == "resident")
# hist(res$jun_aug)  # normal, slight right skewed

# model
local_sp_model <- glmmTMB(
  ja_fdist ~ df_fdist*migrant,
  data = sp_cent_df,
  family = gaussian())

# model diagnostics

# check if the model estimates are reasonable
testDispersion(local_sp_model) 

# summary
summary(local_sp_model) # significant interaction term

confint(local_sp_model, 
        level = 0.95)

emtrends(local_sp_model,
         specs = "migrant", 
         var = "df_fdist")


# global ------------------------------------------------------------------

# check the distritution of the data
hist(sp_lvl_values$gl_fdist) # this is a right skewed distribution

# transform data
hist(sqrt(sp_lvl_values$gl_fdist))
hist(log(sp_lvl_values$gl_fdist))

# model
global_sp_model <- glmmTMB(
  gl_fdist ~ al_fdist*migrant,
  data = sp_cent_df,
  family = gaussian(link = "log"))

summary(global_sp_model) # significant interaction term

confint(global_sp_model, 
        level = 0.95)

emtrends(global_sp_model,
         specs = "migrant", 
         var = "al_fdist")

# model diagnostics

# check if the model estimates are reasonable
testDispersion(global_sp_model) 

# species-level plots -----------------------------------------------------

# local plot --------------------------------------------------------------

# jun_aug vs dec_feb local
(season_sp <- ggplot(sp_cent_df,
                   aes(x = df_fdist, 
                       y = ja_fdist,
                       color = migrant)) +
   geom_point(alpha = .7,
              size = 1.5) +   
   scale_color_manual(values=c("#fed766",
                               "#fe4a49",
                               "#009fb7")) +
   geom_line(aes(y = fitted(local_sp_model),
                 linetype = migrant),
             color = 'black',
             size = 0.6) +
   labs(x = expression(paste("Species-level Dec-Feb distinctiveness")),
        y = expression(paste("Species-level Jun-Aug distinctiveness"))) +
   theme_few() + 
   theme(legend.title=element_blank(),
         legend.text = element_text(size = 6),
         axis.title.x = element_text(size = 7),
         axis.text.x = element_text(size = 6),
         axis.title.y = element_text(size = 7),
         axis.text.y = element_text(size = 6),
         legend.position = "inside",
         legend.position.inside = c(1, 0),
         legend.justification = c(1.1, -0.15)))
 
# sp_bvnb + facet_wrap(nrow = 2,
#                      vars(migrant))

# add boxplots
(local_sp_figure <- ggMarginal(season_sp,
                               type= "boxplot",
                               groupColour = TRUE,
                               groupFill = TRUE,
                               size = 4,
                               lwd = 0.3,
                               width = 0.5))
# save output
# ggsave(plot = local_sp_figure,
#        "./chapter_1/figures/species_figure.png",
#        width = 22, 
#        height = 20,
#        dpi = 300)

# global plot --------------------------------------------------------------

# global vs local
(global_local <- ggplot(sp_cent_df,
                        aes(x = al_fdist, 
                            y = gl_fdist,
                            color = migrant)) +
   geom_point(alpha = .7,
              size = 1.5) +   
   scale_color_manual(values=c("#fed766",
                               "#fe4a49",
                               "#009fb7")) +
   geom_line(aes(y = fitted(global_sp_model),
                 linetype = migrant),
             color = 'black',
             size = 0.6) +
   labs(x = expression(paste("Average species-level local distinctiveness")),
        y = expression(paste("Species-level global distinctiveness"))) +
   theme_few() +
   xlim(0.07,0.3) +
   scale_x_continuous(breaks = c(0.1, 0.2, 0.3)) +
   ylim(0.07,0.3) +
   scale_y_continuous(breaks = c(0.1, 0.2, 0.3)) +
   theme(legend.position = "none",
         legend.title=element_blank(),
         axis.title.x = element_text(size = 7),
         axis.text.x = element_text(size = 6),
         axis.title.y = element_text(size = 7),
         axis.text.y = element_text(size = 6)))

# facet
# global_local + facet_wrap(nrow = 2,
#                      vars(migrant))

# add boxplots
(global_sp_figure <- ggMarginal(global_local,
                               type= "boxplot",
                               groupColour = TRUE,
                               groupFill = TRUE,
                               size = 4,
                               lwd = 0.3,
                               width = 0.5))


# save output
# ggsave(plot = global_sp_figure,
#        "./chapter_1/figures/global_sp_figure.png",
#        width = 22, 
#        height = 20,
#        dpi = 300)




# species-level final plot ---------------------------------------------

# plot together

(sp_fig <- ggarrange(local_sp_figure,
                     global_sp_figure,
                     ncol = 2,
                     labels = c("A", "B"),       
                     font.label = list(size = 14,
                                       face = "bold"),
                     label.x = 0, label.y = 1))

ggsave(plot = sp_fig,
       "./chapter_1/figures/sp_figure.svg",
       width = 180,
       height = 90,
       units = "mm",
       dpi = 300)

# assemblage-level data prep ----------------------------------------------

# create new rasters to mask oceans

ja_local_rast <- ja_rast
values(ja_local_rast) <- fdist_ja_values

df_local_rast <- df_rast
values(df_local_rast) <- fdist_df_values

ja_global_rast <- ja_rast
values(ja_global_rast) <- ja_global_distinct

df_global_rast <- df_rast
values(df_global_rast) <- df_global_distinct

# local

# get assemblage level values by taking row average
# tic()
ja_assem_local <- app(ja_local_rast,
                      mean,
                      na.rm = TRUE) %>% 
  terra::mask(World) %>%
  values()

df_assem_local <- app(df_local_rast,
                      mean,
                      na.rm = TRUE) %>% 
  terra::mask(World) %>% 
  values()
# toc() # takes 13 seconds

# global
# tic()
ja_assem_global <- app(ja_global_rast,
                      mean,
                      na.rm = TRUE) %>% 
  terra::mask(World) %>% 
  values()
df_assem_global <- app(df_global_rast,
                      mean,
                      na.rm = TRUE) %>% 
  terra::mask(World) %>% 
  values()
# toc() # takes 11 seconds

# create dataframe with all assemblage-level values and lat and long coordinates 

assem_lvl_values <- cbind(latlong,
                          ja_assem_local,
                          df_assem_local, 
                          ja_assem_global,
                          df_assem_global) %>% 
  as.data.frame()

colnames(assem_lvl_values) <- c("long",
                                "lat",
                                "ja_assem_local",
                                "df_assem_local",
                                "ja_assem_global",
                                "df_assem_global")

assem_lvl_values <- assem_lvl_values %>% 
  #replace NaN values from nonbreeding raster to NA 
  mutate_all(~ifelse(is.nan(.), NA, .)) %>% 
  mutate(Hemisphere = ifelse(lat > 30, "Northern", ifelse(lat < -30, "Southern", "Equator")),
         Hemisphere = factor(Hemisphere, levels = c("Northern", 
                                                    "Equator", 
                                                    "Southern"))) %>%
  mutate(abs_lat = abs(lat)) %>% 
  mutate(local_diff = ja_assem_local - df_assem_local,
         global_diff = ja_assem_global - df_assem_global) %>% 
  # na.omit() %>% 
  mutate(lat_group = as.integer(floor(lat / 10)),
         lat_band = as.integer(floor(lat / 10) * 10),
         abs_lat_band = as.integer((floor(abs_lat / 10) * 10)))

# str(assem_lvl_values) # check the structure of the data to ensure it's correct

# save output for later use
# saveRDS(assem_lvl_values,
#         "./chapter_1/data/site_x_spp/assem_lvl_values.rds")

# read in values
assem_lvl_values <- readRDS("./chapter_1/data/site_x_spp/assem_lvl_values.rds")

# assemblage-level analysis -----------------------------------------------
# spat auto correlation ---------------------------------------------------

# calculate global Moran's I

# local
app(ja_local_rast,mean,na.rm = TRUE) %>% 
  mask(World) %>% 
  # uses Queen's case for weighting
  terra::autocor(global = TRUE,
                 method="moran")
# I = 0.7413534 

app(df_local_rast,mean,na.rm = TRUE) %>% 
  mask(World) %>% 
  # uses Queen's case for weighting
  terra::autocor(global = TRUE,
                 method="moran")
# I = 0.7743079

# global 
app(ja_global_rast,mean,na.rm = TRUE) %>% 
  mask(World) %>% 
  # uses Queen's case for weighting
  terra::autocor(global = TRUE,
                 method="moran")
# I = 0.7132521 

app(df_global_rast,mean,na.rm = TRUE) %>% 
  mask(World) %>% 
  # uses Queen's case for weighting
  terra::autocor(global = TRUE,
                 method="moran")
# I = 0.8309802

# strong spatial autocorrelation of raw values

# local -------------------------------------------------------------------

# look at response variable distribution
# hist(assem_lvl_values$ja_assem_local) #  normally distributed

# model
local_assem_model <- glmmTMB(
  ja_assem_local ~ df_assem_local*lat,
  data = assem_lvl_values,
  family = gaussian())

summary(local_assem_model) # significant interaction term

confint(local_assem_model, 
        level = 0.95)



# simulate residuals
lcl_res <- simulateResiduals(local_assem_model)

# coordinates
lcl_cord <- assem_lvl_values %>% 
  dplyr::select(long,
                lat,
                ja_assem_local,
                df_assem_local) %>% 
  na.omit()

# check if model residuals are spatially autocorrelated
testSpatialAutocorrelation(lcl_res,
                           x = lcl_cord$long,
                           y = lcl_cord$lat) 

# check if the model estimates are reasonable
testDispersion(local_assem_model) 
check_model(local_assem_model) # looks good

# global ------------------------------------------------------------------

# look at response variable distribution
hist(log(assem_lvl_values$ja_assem_global)) # pretty normally distributed
skewness(log(assem_lvl_values$ja_assem_global), na.rm = TRUE) 

# model
global_assem_model <- glmmTMB(
  ja_assem_global ~ df_assem_global*lat,
  data = assem_lvl_values,
  family = gaussian())

summary(global_assem_model) # significant interaction term

confint(global_assem_model, 
        level = 0.95)


# simulate residuals
glb_res <- simulateResiduals(global_assem_model)

# coordinates
glb_cord <- assem_lvl_values %>% 
  dplyr::select(long,
                lat,
                ja_assem_global,
                df_assem_global) %>% 
  na.omit()

# check if model residuals are spatially autocorrelated
testSpatialAutocorrelation(glb_res,
                           x = glb_cord$long,
                           y = glb_cord$lat) 

# check if the model estimates are reasonable
testDispersion(global_assem_model) 
check_model(global_assem_model) # looks good

summary(global_assem_model) # significant interaction term

# assemblage-level plots --------------------------------------------------

# local plot --------------------------------------------------------------

local_assem_predict <- predictions(local_assem_model,
                                   newdata = datagrid(df_assem_local = assem_lvl_values$df_assem_local, 
                                                 lat = assem_lvl_values$lat_band),
                                   re.form=NA)

# jun-aug vs dec-feb local
(local_jvd <- ggplot(assem_lvl_values,
                    aes(x = df_assem_local, 
                        y = ja_assem_local,
                        color=lat)) +
   geom_point(alpha = 0.5,
              size = 1) +
   scale_colour_gradient2(low = "#BE3428FF",
                          mid = "#DABD61FF",
                          high = "#3A488AFF",
                          name = "Latitude") +
   geom_abline(slope = 1, 
               intercept = 0,
               linetype = "dashed",
               color = "black") +
   geom_line(data = local_assem_predict,
             aes(y = estimate,
                 group = lat),
             size = .5) +
   xlim(0,0.32) +
   ylim(0,0.32) +
   labs(x = expression(paste("Dec-Feb FDist" [A])),
        y = expression(paste("Jun-Aug FDist" [A])),
        title = ' ') +
   theme_few() + 
   theme(legend.position = "right"))

ggsave(plot = local_jvd,
       "./chapter_1/figures/local_jvd.png",
       width = 5, height = 5)




# global plot -------------------------------------------------------------

global_assem_predict <- predictions(global_assem_model,
                                   newdata = datagrid(df_assem_global = assem_lvl_values$df_assem_global, 
                                                      lat = assem_lvl_values$lat_band),
                                   re.form=NA)

# breed vs nonbreed local
(global_jvd <- ggplot(assem_lvl_values,
                    aes(x = df_assem_global, 
                        y = ja_assem_global,
                        color=lat)) +
    geom_point(alpha = 0.5,
               size = 1) +
    scale_colour_gradient2(low = "#BE3428FF",
                           mid = "#DABD61FF",
                           high = "#3A488AFF",
                           name = "Latitude") +
    geom_abline(slope = 1, 
                intercept = 0,
                linetype = "dashed",
                color = "black") +
    geom_line(data = global_assem_predict,
              aes(y = estimate,
                  group = lat),
              size = .5) +
    # xlim(0,0.32) +
    # ylim(0,0.32) +
    labs(x = expression(paste("Dec-Feb FDist" [A])),
         y = expression(paste("Jun-Aug FDist" [A])),
         title = ' ') +
    theme_few() + 
    theme(legend.position = "right"))

ggsave(plot = global_jvd,
       "./chapter_1/figures/global_jvd.png",
       width = 5, height = 5)

# assemblage-level final plot ---------------------------------------------

(assemblage_fig <- ggarrange(local_jvd, global_jvd,
                             common.legend = TRUE,
                             legend = "bottom",
                             label.x = 1,
                             ncol = 1, nrow = 2))

# ggsave(plot = assemblage_fig,
#        "./chapter_1/figures/assemblage_fig.png",
#        width = 3.07, height = 5.28)

# toc()


# anova -------------------------------------------------------------------

# global distinctiveness anova. test whether means of groups are different
  
gl_aov <- aov(gl_fdist ~ migrant, data = sp_cent_df)
summary(gl_aov)
TukeyHSD(gl_aov)

# local distinctiveness anova. test whether means of groups are different

al_aov <- aov(al_fdist ~ migrant, data = sp_cent_df)
summary(al_aov)
TukeyHSD(al_aov)

ja_aov <- aov(ja_fdist ~ migrant, data = sp_cent_df)
summary(ja_aov)
TukeyHSD(ja_aov)

df_aov <- aov(df_fdist ~ migrant, data = sp_cent_df)
summary(df_aov)
TukeyHSD(df_aov)


# t-tests -----------------------------------------------------------------

# conduct t-test to determine whether migrant and resident global distinctiveness group means are different

global_values <- sp_lvl_values %>% 
  select(global_di,
         migrant) 


t.test(global_di ~ migrant, 
       data = global_values, 
       var.equal = FALSE) 


# t-test to determine whether migrant and resident average local distinctiveness group means are different

local_values <- sp_lvl_values %>% 
  select(local_di,
         migrant) 


t.test(local_di ~ migrant, 
       data = local_values, 
       var.equal = FALSE) 


# conduct t-test to determine whether mig and resident are locally different in each season 

# breeding
# are migrant global and local different
ja_values <- sp_lvl_values %>% 
  select(jun_aug,
         migrant) 

t.test(jun_aug ~ migrant, 
       data = ja_values, 
       var.equal = FALSE) 

# dec-feb
df_values <- sp_lvl_values %>% 
  select(dec_feb,
         migrant) 

t.test(dec_feb ~ migrant, 
       data = df_values, 
       var.equal = FALSE) 


# seasonal differences models ---------------------------------------------
# local -------------------------------------------------------------------

# model the seasonal difference in assemblage-level local and global fdist as a function of latitude, including quadratic term to capture the non-linearity of this relationship

# local
local_diff_model <- glmmTMB(
  local_diff ~ poly(lat,2),
  data = assem_lvl_values,
  family = gaussian())

summary(local_diff_model)

# simulate residuals
lcl_diff_res <- simulateResiduals(local_diff_model)

# coordinates
lcl_diff_cord <- assem_lvl_values %>% 
  dplyr::select(long,
                lat,
                local_diff) %>% 
  na.omit()

# check if model residuals are spatially autocorrelated
testSpatialAutocorrelation(lcl_diff_res,
                           x = lcl_diff_cord$long,
                           y = lcl_diff_cord$lat) 


# see if model estimates are reasonable
testDispersion(local_diff_model) # they are

# global ------------------------------------------------------------------

global_diff_model <- glmmTMB(
  global_diff ~ poly(lat,2),
  data = assem_lvl_values,
  family = gaussian())

# check output
summary(global_diff_model)

# simulate residuals
glbl_diff_res <- simulateResiduals(global_diff_model)

# coordinates
glbl_diff_cord <- assem_lvl_values %>% 
  dplyr::select(long,
                lat,
                global_diff) %>% 
  na.omit()

# check if model residuals are spatially autocorrelated
testSpatialAutocorrelation(glbl_diff_res,
                           x = glbl_diff_cord$long,
                           y = glbl_diff_cord$lat) 

# see if model estimates are reasonable
testDispersion(local_diff_model) # they are







local_diff_df <- predictions(diff_model,
                       newdata = datagrid(df_assem_local = assem_lvl_values$df_assem_local, 
                                          lat = assem_lvl_values$lat_band),
                       re.form=NA)


hist(assem_lvl_values$local_diff)
hist(assem_lvl_values$global_diff)


(local_diff <- ggplot(assem_lvl_values,
        aes(x = lat, 
            y = local_diff
            # color=lat
        )) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_line(data = local_diff_df,
              aes(y = estimate),
              color = "red",
              size = 1) +
    # coord_flip() +
    # xlim(0,0.32) +
    ylim(-.1,.1) +
    labs(y = expression(paste("∆Local FDist"[A])),
         x = expression(paste("Latitude")),
         title = ' ') +
    theme_few() + 
    theme(legend.position = "bottom"))

ggsave(plot = local_diff,
       "./chapter_1/figures/local_diff.png",width = 6, height = 4)


# global ------------------------------------------------------------------

diff_modelII <- glmmTMB(
  global_diff ~ poly(lat,2),
  data = assem_lvl_values,
  family = gaussian())

summary(diff_modelII)

testDispersion(diff_model) 

global_diff_df <- predictions(diff_modelII,
                             newdata = datagrid(df_assem_local = assem_lvl_values$df_assem_local, 
                                                lat = assem_lvl_values$lat_band),
                             re.form=NA)

(global_diff <- ggplot(assem_lvl_values,
                      aes(x = lat, 
                          y = global_diff
                          # color=lat
                      )) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_line(data = global_diff_df,
              aes(y = estimate),
              color = "red",
              size = 1) +
    # coord_flip() +
    # xlim(-.1,.1) +
    ylim(-.1,.1) +
    labs(y = expression(paste("∆Global FDist"[A])),
         x = expression(paste("Latitude")),
         title = ' ') +
    theme_few() + 
    theme(legend.position = "bottom"))


ggsave(plot = global_diff,
       "./chapter_1/figures/global_diff_mod.png",width = 6, height = 4)




# (side_plot <- ggarrange(local_diff, global_diff,
#                              common.legend = TRUE,
#                              legend = "bottom",
#                              label.x = 1,
#                              ncol = 2, nrow = 1))



