# quality of functional space and pcoa

# libraries ---------------------------------------------------------------

# data manipulation and cleaning
library(tidyverse)
library(ape)
library(phytools)
library(magrittr)

# functional diversity
library(mFD)

# visulation 
library(ggplot2)
library(gridExtra)
library(ggtree)
library(ggtreeExtra)
library(ggrepel)
library(ggnewscale)
library(tidytree)
library(treeio)
library(paletteer)
library(scales)
library(viridis)
library(ggpubr)
library(ggdensity)
library(patchwork)

# misc
library(tictoc)
library(beepr)

set.seed(28)

# data --------------------------------------------------------------------

# Gower's distance
gower_dist <- readRDS('./chapter_1/data/gowers_distance/gowers_distance_final_df.rds') %>%
  as.dist()

# trait data
traits <- read.csv('./chapter_1/data/trait_data/final_trait_dataframes/trait_data_final.csv')


# global distinctiveness values 
global_distinct <- read.csv("./chapter_1/data/functional_distinctiveness_values/new_global_distinctiveness_values.csv")

# jun-aug local distinctiveness values
ave_sp_ja <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds") %>% 
  apply(2,
        mean,
        na.rm = TRUE) 

# dec-feb local distinctiveness values
ave_sp_df <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds") %>% 
  apply(2,
        mean,
        na.rm = TRUE) 

# migrant id
migrant_id <- read.csv("./chapter_1/data/migrant_id/migrant_id_final.csv")

# raw trait data
traits <- read.csv('./chapter_1/data/trait_data/final_trait_dataframes/trait_data_final.csv')


# species centroids
sp_cent_df <- readRDS('./chapter_1/data/sp_cent_df.rds')
# data prep ---------------------------------------------------------------

# filter the original trait dataframe to just species in our study. This eleminates any subspecies in the original trait datafram

traits_filtered <- traits %>% 
  dplyr::filter(scientific_name %in% global_distinct$species)  %>%
  # remove phylogenetic eigen vectors from data imputation
  select(-starts_with("phylo_")) %>%  
  # make vertebrates one column
  mutate(diet_vert = diet_vend + diet_vect + diet_vfish + diet_vunk) %>%
  select(-c(
    "diet_vend",
    "diet_vect",
    "diet_vect",
    "diet_vfish",
    "diet_vunk")) %>% 
  relocate(diet_vert, 
           .after = diet_inv)


# combine species-level distinctiveness values into a single dataframe
sp_lvl_values <- cbind(ave_sp_ja,
                       ave_sp_df, 
                       global_distinct$global_distinctiveness) %>% 
  as.data.frame() %>% 
  rownames_to_column("species") %>% 
  dplyr::filter(species %in% traits_filtered$scientific_name) %>%
  # identify migrants
  mutate(
    # create a new column to identify migrants
    migrant = ifelse(species %in% migrant_id$species, "migrant",
                          "resident"),
    # create to average jun-aug and dec-feb fdist 
    local_di = rowMeans(select(., ave_sp_ja,
                               ave_sp_df), 
                        na.rm = TRUE)) %>%
  rename(global_distinctiveness = V3) %>% 
  mutate(migrant = str_replace(migrant,"resident", "Resident"),
         migrant = str_replace(migrant,"migrant", "Migrant"),
         orders = traits_filtered$order,
         family = traits_filtered$family,
         local_diff = ave_sp_ja - ave_sp_df,
         delta_ave = global_distinctiveness - local_di,
         abs_diff = abs(delta_ave),
         abs_local_diff = abs(local_diff))

# quality of functional space ---------------------------------------------

# quality of functional space calculation

# tic("quality of functional space calcution")
# fspace_qual <- quality.fspaces(gower_dist,
#                                fdendro = NULL,
#                                maxdim_pcoa = 10,
#                                deviation_weighting = c("absolute",
#                                                        "squared"),
#                                fdist_scaling = c(TRUE, FALSE))
# toc() # this took ~1 hr on the super computer

# save output
# saveRDS(fspace_qual,
#         "./chapter_1/data/fspace_quality/fspace_qual.rds")

# read in data
fspace_qual <- readRDS("./chapter_1/data/fspace_quality/fspace_qual.rds")

# retrieve the functional space associated with minimal quality metric: 
apply(fspace_qual$quality_fspaces, 2, which.min) # 7 dimension best represents the functional space

# view(fspace_qual$quality_fspaces) looks like at 4 dimensions they begin diminish 

# plot the quality metrics of each space
qual_met <- fspace_qual$quality_fspaces %>%
  tibble::as_tibble(rownames = "Funct.space") %>%
  tidyr::pivot_longer(cols =! Funct.space,
                      names_to = "Quality_metric",
                      values_to = "Quality") %>% 
  dplyr::filter(Quality_metric == "rmsd") %>% 
  mutate(Funct.space = factor(Funct.space,
                              levels = c(paste0("pcoa_", 1:9, "d"), "pcoa_10d")))
levels(qual_met$Funct.space) 


(qual_plot <- ggplot(qual_met,
                     aes(x = Funct.space,
                         y = Quality)) +
    geom_bar(stat="identity") +
    labs(x = "Functional space",
         y = " RMSD",
         color = "Quality metric",
         shape = "Quality metric") +
    theme_minimal() +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          # legend.key.size = unit(1.5, 'cm'), 
          # legend.text = element_text(size = 15, 
          #                            hjust = 0.5 ),
          # legend.title = element_text(size = 20),
          legend.position = "right"))

# save plot
# ggsave(plot = qual_plot,
#        "./chapter_1/figures/qual_plot.png",
#        width = 14,
#        height = 8)

# trait space -------------------------------------------------------------

# the output of quality of functional space also contains to the prinicpal coordinate analysis (pcoa) used for the calculation. the pcoa is used to make the trait space

# extract pcoa
pcoa <- fspace_qual$details_fspaces

# extract species position in pc space (i.e., princinal coordinate score)

sp_postion <- pcoa$sp_pc_coord # a matrix containing species coordinates for the first 10 eigen vectors.

# calculate the percentage of variance explained by the first ten prinicpal coordinate (pc) axes
sp_eigenvalues <- pcoa$pc_eigenvalues

# plot the eigenvalues and interpret
barplot(sp_eigenvalues$Relative_eig,
        names.arg = paste('PC', 1:10),
        main = "Proportion of varition explained")

sum(sp_eigenvalues$Relative_eig[1:4]) # first four PCs explain 85% of variation in the data


# trait correlations ------------------------------------------------------

# convert trait traits_filtered to have species as rows and traits columns
traits_mod <- traits_filtered %>%
  # remove this
  dplyr::select(-c('order',
                   'family')) %>%
  # make species rownames
  column_to_rownames("scientific_name")

# check to make sure names are in the same order
sp_postionII <- sp_postion[row.names(sp_postion) %in% row.names(traits_mod),]

# add on addition information to pcoa scores
pcoa_df <- sp_postionII %>% 
  as.data.frame() %>% 
  rownames_to_column("species") %>% 
  dplyr::left_join(sp_lvl_values, by = "species")

# find which traits each PC axes correlates most strongly with

# list to store results in
pc_cor <- list()
cor_val <- list()

# subset to just get pc axes
pc_axes <- pcoa_df %>% 
  dplyr::select(starts_with("PC"))

# loop through and correlate the each species' pc score for each axes and correlate them with the raw trait values
for (i in 1:10) {
  
  pcoa_n <- pc_axes[,i]
  
  for (j in 1:29) {
    
    pc_cor[[j]] <- cor(pcoa_n,
                       traits_mod[,j],
                       method = "spearman", 
                       use = "complete.obs")
  }
  cor_val[[i]] <- do.call(cbind,pc_cor)
  
}

pc_cor_mat <- do.call(rbind,cor_val)
colnames(pc_cor_mat) <- colnames(traits_mod[,1:29])

# transpose pc_cor_mat so that traits are rows and colums are PC axes
pc_cor_matII <- t(pc_cor_mat)

# top correlations

#PC1. for strat ground 0.891983781
#PC2. tarsus length -0.63217205
#PC3. diet_inv 0.78178808
#PC4. clutch_size 0.6240082011
#PC5. clutch_size -0.6011604
#PC6. diet seed -0.41483395
#PC7. body mass -0.430082311
#PC8. diet_inv 0.476529436
#PC9. diet fruit -0.36266503
#PC10.hand wing index -0.323418362


# convert to a dataframe to be used for plotting
pc_cor_df <- pc_cor_matII %>%
  as.data.frame() 

# change column names to PC axes
colnames(pc_cor_df) <- paste0("PC",1:10)

# change row names to trait
rownames(pc_cor_df) <- c("Beak culmen",
                         "Beak nares",
                         "Beak width",
                         "Beak depth",
                         "Tarsus length",
                         "Wing length",
                         "Kipps distance",
                         "First secondary",
                         "Hand wing index",
                         "Tail length",
                         "Body mass",
                         "Invertebrate",
                         "Vertebrate",
                         "Carrion",
                         "Fruits",
                         "Seeds",
                         "Nectar",
                         "Other plant material",
                         "Below water surface foraging",
                         "Around water surface foraging",
                         "Ground foraging",
                         "Understory foraging",
                         "Mid-canopy foraging",
                         "Canopy foraging",
                         "Aerial foraging",
                         "Pelagic specialist",
                         "Nocturnality",
                         "Clutch size",
                         "Generation length")

# labels for plotting
# labels <-  pc_cor_df 

pc_cor_df <- pc_cor_df %>% 
  rownames_to_column("trait")

# # get max and min values for each trait and corresponding column index
# max_values <- apply(labels, 1, max)
# min_values <- apply(labels, 1, min)
# max_indices <- apply(labels, 1, which.max)
# min_indices <- apply(labels, 1, which.min)
# 
# # get column names
# max_column_names <- colnames(labels)[max_indices]
# min_column_names <- colnames(labels)[min_indices]
# 
# # create df
# label_df <- data.frame(max_value = max_values, 
#                        max_column_names = max_column_names,
#                        min_values = min_values,
#                        min_column_names = min_column_names)


# take the absolute value
pc_cor_df_abs <- pc_cor_df %>% 
  dplyr::mutate(across(starts_with("PC"), ~ abs(.)))

pc1_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC1 > 0.6) %>%
  pull(trait)


pc2_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC2 > 0.6)  %>%
  pull(trait)


# pc12 labels
pc12_labels <- unique(c(pc1_labels,pc2_labels))

# create df for plotting traits

all_pc12_traits_df <- pc_cor_df %>%
  dplyr::filter(trait %in% pc12_labels) %>%
  dplyr::select(trait,
                PC1,
                PC2) 

pc1_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC1 > 0.6) %>%
  pull(trait)


pc2_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC2 > 0.6)  %>%
  pull(trait)


# pc12 labels

pc3_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC3 > 0.6) %>%
  pull(trait)


pc4_labels <- pc_cor_df_abs %>%
  dplyr::filter(PC4 > 0.6)  %>%
  pull(trait)

pc34_labels <- unique(c(pc3_labels,pc4_labels))

# create df for plotting traits

all_pc34_traits_df <- pc_cor_df %>%
  dplyr::filter(trait %in% pc34_labels) %>%
  dplyr::select(trait,
                PC3,
                PC4) 


# resident migrant trait correlations -------------------------------------

# prep data to idenify migrant groups to be joined on to the pcoa data
sp_cent_df <- sp_cent_df %>% 
  mutate(
    abs_lat_cent = abs(ja_lat),
    migrant = case_when(
      species %in% migrant_id$species ~ "Migrant",
      abs_lat_cent >= 30  ~ "Non-tropical resident",
      abs_lat_cent >= -30 & abs_lat_cent < 30  ~ "Tropical resident"
    ))

# add to pcoa data
pcoa_df <- pcoa_df %>% 
  dplyr::select(-migrant) %>% 
  dplyr::left_join(sp_cent_df,
                   by = 'species')


# pc12 correlations -------------------------------------------------------

# create a seprate df for migrant and resident pc scores
mig_pcoa <- pcoa_df %>% 
  dplyr::filter(migrant == "Migrant")
trp_res_pcoa <- pcoa_df %>% 
  dplyr::filter(migrant == "Tropical resident")
nn_trp_res_pcoa <- pcoa_df %>% 
  dplyr::filter(migrant == "Non-tropical resident")

# create vector of migrant and resident names
mig_name <- mig_pcoa$species
trp_res_name <- trp_res_pcoa$species
nn_trp_res_name <- nn_trp_res_pcoa$species

# find which migrant and resident traits each PC axes correlates most strongly with


# list to values in for later
mig_pc_cor <- list()
mig_cor_val <- list()

trp_res_pc_cor <- list()
trp_res_cor_val <- list()

nn_trp_res_pc_cor <- list()
nn_trp_res_cor_val <- list()


# get pc axes for migrants and residents
mig_pc_axes <- mig_pcoa %>% 
  dplyr::select(starts_with("PC"))

trp_res_pc_axes <- trp_res_pcoa %>% 
  dplyr::select(starts_with("PC"))

nn_trp_res_pc_axes <- nn_trp_res_pcoa %>% 
  dplyr::select(starts_with("PC"))

# subset the trait dataframe to get migrant and resident trait values
mig_trait_value <- traits_mod[rownames(traits_mod) %in% mig_name,]
trp_res_trait_value <- traits_mod[rownames(traits_mod) %in% trp_res_name,]
nn_trp_res_trait_value <- traits_mod[rownames(traits_mod) %in% nn_trp_res_name,]

# correlate each pc axes with resident trait values
for (i in 1:10) {
  
  pcoa_n <- trp_res_pc_axes[,i]
  
  for (j in 1:29) {
    
    trp_res_pc_cor[[j]] <- cor(pcoa_n,
                           trp_res_trait_value[,j],
                           method = "spearman", 
                           use = "complete.obs")
  }
  trp_res_cor_val[[i]] <- do.call(cbind,trp_res_pc_cor)
  
}

trp_res_pc_cor_mat <- do.call(rbind,trp_res_cor_val)
colnames(trp_res_pc_cor_mat) <- colnames(traits_mod[,1:29])

apply(trp_res_pc_cor_mat,1,FUN = max)
apply(trp_res_pc_cor_mat,1,FUN = min)

# correlate each pc axes with non-tropical resident trait values
for (i in 1:10) {
  
  pcoa_n <- nn_trp_res_pc_axes[,i]
  
  for (j in 1:29) {
    
    nn_trp_res_pc_cor[[j]] <- cor(pcoa_n,
                                  nn_trp_res_trait_value[,j],
                               method = "spearman", 
                               use = "complete.obs")
  }
  nn_trp_res_cor_val[[i]] <- do.call(cbind,nn_trp_res_pc_cor)
  
}

nn_trp_res_pc_cor_mat <- do.call(rbind,nn_trp_res_cor_val)
colnames(nn_trp_res_pc_cor_mat) <- colnames(traits_mod[,1:29])

apply(nn_trp_res_pc_cor_mat,1,FUN = max)
apply(nn_trp_res_pc_cor_mat,1,FUN = min)


# correlate each pc axes with migrant trait values
for (i in 1:10) {
  
  pcoa_n <- mig_pc_axes[,i]
  
  for (j in 1:29) {
    
    mig_pc_cor[[j]] <- cor(pcoa_n,
                           mig_trait_value[,j],
                           method = "spearman", 
                           use = "complete.obs")
  }
  mig_cor_val[[i]] <- do.call(cbind,mig_pc_cor)
  
}


mig_pc_cor_mat <- do.call(rbind,mig_cor_val)
colnames(mig_pc_cor_mat) <- colnames(traits_mod[,1:29])

apply(mig_pc_cor_mat,1,FUN = max)
apply(mig_pc_cor_mat,1,FUN = min)

# used for plotting
trp_res_pc_cor_df <- t(trp_res_pc_cor_mat) %>% 
  as.data.frame() %>% 
  select(-c("V8",
            "V9",
            "V10"))

nn_trp_res_pc_cor_df <- t(nn_trp_res_pc_cor_mat) %>% 
  as.data.frame() %>% 
  select(-c("V8",
            "V9",
            "V10"))

# used for plotting
mig_pc_cor_df <- t(mig_pc_cor_mat) %>% 
  as.data.frame() %>% 
  select(-c("V8",
            "V9",
            "V10"))


colnames(trp_res_pc_cor_df) <- paste0("PC",1:7)
rownames(trp_res_pc_cor_df) <- c("Beak culmen",
                             "Beak nares",
                             "Beak width",
                             "Beak depth",
                             "Tarsus length",
                             "Wing length",
                             "Kipps distance",
                             "Secondary1",
                             "Hand wing index",
                             "Tail length",
                             "Body mass",
                             "Invertebrate",
                             "Vertebrate",
                             "Carrion",
                             "Fruits",
                             "Seeds",
                             "Nectar",
                             "Other plant material",
                             "Below water surface foraging",
                             "Around water surface foraging",
                             "Ground foraging",
                             "Understory foraging",
                             "Mid-canopy foraging",
                             "Canopy foraging",
                             "Ariel foraging",
                             "Pelagic specialist",
                             "Nocturnality",
                             "Clutch size",
                             "Generation length")



colnames(nn_trp_res_pc_cor_df) <- paste0("PC",1:7)
rownames(nn_trp_res_pc_cor_df) <- c("Beak culmen",
                                 "Beak nares",
                                 "Beak width",
                                 "Beak depth",
                                 "Tarsus length",
                                 "Wing length",
                                 "Kipps distance",
                                 "Secondary1",
                                 "Hand wing index",
                                 "Tail length",
                                 "Body mass",
                                 "Invertebrate",
                                 "Vertebrate",
                                 "Carrion",
                                 "Fruits",
                                 "Seeds",
                                 "Nectar",
                                 "Other plant material",
                                 "Below water surface foraging",
                                 "Around water surface foraging",
                                 "Ground foraging",
                                 "Understory foraging",
                                 "Mid-canopy foraging",
                                 "Canopy foraging",
                                 "Ariel foraging",
                                 "Pelagic specialist",
                                 "Nocturnality",
                                 "Clutch size",
                                 "Generation length")



colnames(mig_pc_cor_df) <- paste0("PC",1:7)
rownames(mig_pc_cor_df) <- c("Beak culmen",
                             "Beak nares",
                             "Beak width",
                             "Beak depth",
                             "Tarsus length",
                             "Wing length",
                             "Kipps distance",
                             "First secondary",
                             "Hand wing index",
                             "Tail length",
                             "Body mass",
                             "Invertebrate",
                             "Vertebrate",
                             "Carrion",
                             "Fruits",
                             "Seeds",
                             "Nectar",
                             "Other plant material",
                             "Below water surface foraging",
                             "Around water surface foraging",
                             "Ground foraging",
                             "Understory foraging",
                             "Mid-canopy foraging",
                             "Canopy foraging",
                             "Ariel foraging",
                             "Pelagic specialist",
                             "Nocturnality",
                             "Clutch size",
                             "Generation length")

# labels for plotting
labels <-  trp_res_pc_cor_df 

# take the absolute value
trp_res_pc_cor_abs <- trp_res_pc_cor_df %>% 
  dplyr::mutate(across(starts_with("PC"), ~ abs(.)))

nn_trp_res_pc_cor_abs <- nn_trp_res_pc_cor_df %>% 
  dplyr::mutate(across(starts_with("PC"), ~ abs(.)))

# take the absolute value
mig_pc_cor_abs <- mig_pc_cor_df %>% 
  dplyr::mutate(across(starts_with("PC"), ~ abs(.)))

mig_pc1_labels <- mig_pc_cor_abs %>%
  dplyr::filter(PC1 >= 0.6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

mig_pc2_labels <- mig_pc_cor_abs %>%
  dplyr::filter(PC2 >= 0.6)  %>%
  rownames_to_column("trait") %>% 
  pull(trait)

trp_res_pc1_labels <- trp_res_pc_cor_abs %>%
  dplyr::filter(PC1 >= 0.6)  %>%
  rownames_to_column("trait") %>% 
  pull(trait)

trp_res_pc2_labels <- trp_res_pc_cor_abs %>%
  dplyr::filter(PC2 >= 0.6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

nn_trp_res_pc1_labels <- nn_trp_res_pc_cor_abs %>%
  dplyr::filter(PC1 >= 0.6)  %>%
  rownames_to_column("trait") %>% 
  pull(trait)

nn_trp_res_pc2_labels <- nn_trp_res_pc_cor_abs %>%
  dplyr::filter(PC2 >= 0.6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

# pc12 labels
mig_PC12_labels <- unique(c(mig_pc1_labels,
                            mig_pc2_labels))

trp_res_PC12_labels <- unique(c(trp_res_pc1_labels,
                                trp_res_pc2_labels))

nn_trp_res_PC12_labels <- unique(c(nn_trp_res_pc1_labels,
                                nn_trp_res_pc2_labels))


# identify traits shared by all groups

all_PC12_labels <- Reduce(intersect, 
                          list(mig_PC12_labels,
                               trp_res_PC12_labels,
                               nn_trp_res_PC12_labels))

# identify traits migrants and tropical residents shared

mig_trp_res <- intersect(mig_PC12_labels,
                         trp_res_PC12_labels)
# share ground foraging and tarsus length

# identify traits migrants and non-tropical residents shared
mig_nn_trp_res <- intersect(mig_PC12_labels,
                            nn_trp_res_PC12_labels)
# share Ground foraging beak culmen Tarsus length Body mass Generation length

# res <- intersect(trp_res_PC12_labels,
#                             nn_trp_res_PC12_labels)

res <- "Mid-canopy foraging"

# identify trait only migrants have
mig_PC12_label_fin <- Reduce(setdiff, 
               list(mig_PC12_labels,
                    trp_res_PC12_labels,
                    nn_trp_res_PC12_labels))

# identify trait only tropical residents have
trp_res_PC12_labels_fin <- Reduce(setdiff, 
                                  list(trp_res_PC12_labels,
                                       mig_PC12_labels,
                                       nn_trp_res_PC12_labels))
# none

# identify trait only non-tropical residents have
nn_trp_res_PC12_labels_fin <- Reduce(setdiff, 
                                  list(nn_trp_res_PC12_labels,
                                       trp_res_PC12_labels,
                                       mig_PC12_labels
                                       ))
# nectar

# create df for plotting traits

all_pc12_traits_df <- pc_cor_df %>%
  dplyr::filter(trait %in% c(all_PC12_labels,
                             mig_trp_res,
                             mig_nn_trp_res,
                             mig_PC12_label_fin,
                             trp_res_PC12_labels_fin,
                             nn_trp_res_PC12_labels_fin,

res
                             )) %>%
  
  dplyr::select(trait,
                PC1,
                PC2) %>%  
  mutate(migrant_trait = case_when(
    # traits shared by all
    trait %in% all_PC12_labels ~ "all",
    # traits migrants and tropical residents share
    trait %in% mig_trp_res ~ "mig & trp res",
    # traits migrants and non-tropical residents share
    trait %in% mig_nn_trp_res ~ "mig & nn-trp res",
    # traits residents share
    trait %in% res ~ "res",
    # traits only migrants have
    trait %in% mig_PC12_label_fin ~ "migrant",
    # traits only tropical residents have
    trait %in% trp_res_PC12_labels_fin ~ "tropical resident",
    # traits only non-tropical residents have
    trait %in% nn_trp_res_PC12_labels_fin ~ "non-tropical",
    # traits non-tropical and tropical residents have
    trait %in% nn_trp_res_PC12_labels_fin ~ "res"))


# pc34 correlations -------------------------------------------------------

# PC3
mig_pc3_labels <- mig_pc_cor_abs %>%
  dplyr::filter(PC3 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

nn_trp_res_pc3_labels <- nn_trp_res_pc_cor_abs %>%
  dplyr::filter(PC3 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

trp_res_pc3_labels <- trp_res_pc_cor_abs %>%
  dplyr::filter(PC3 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)


# PC4
mig_pc4_labels <- mig_pc_cor_abs %>%
  dplyr::filter(PC4 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

nn_trp_res_pc4_labels <- nn_trp_res_pc_cor_abs %>%
  dplyr::filter(PC4 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)

trp_res_pc4_labels <- trp_res_pc_cor_abs %>%
  dplyr::filter(PC4 >= .6) %>%
  rownames_to_column("trait") %>% 
  pull(trait)



# pc34 labels
mig_PC34_labels <- unique(c(mig_pc3_labels,
                            mig_pc4_labels))

trp_res_PC34_labels <- unique(c(trp_res_pc3_labels,
                                trp_res_pc4_labels))

nn_trp_res_PC34_labels <- unique(
  c(nn_trp_res_pc3_labels,
    nn_trp_res_pc4_labels))

# identify traits shared by all groups

all_PC34_labels <- Reduce(intersect, 
                          list(mig_PC34_labels,
                               trp_res_PC34_labels,
                               nn_trp_res_PC34_labels))

# "Invertebrate"

# identify traits migrants and tropical residents shared

mig_trp_res <- intersect(mig_PC34_labels,
                         trp_res_PC34_labels)
# share Invertebrate

# identify traits migrants and non-tropical residents shared
mig_nn_trp_res <- intersect(mig_PC34_labels,
                            nn_trp_res_PC34_labels)
# share beak width,depth, wing length, kipps, invert, and clutch size

# identify trait only migrants have
mig_PC34_label_fin <- Reduce(setdiff, 
                             list(mig_PC34_labels,
                                  trp_res_PC34_labels,
                                  nn_trp_res_PC34_labels))

# identify trait only tropical residents have
trp_res_PC34_labels_fin <- Reduce(setdiff,
                                  list(trp_res_PC34_labels,
                                       mig_PC34_labels,
                                       nn_trp_res_PC34_labels))
# none

# identify trait only non-tropical residents have
nn_trp_res_PC34_labels_fin <- Reduce(setdiff, 
                                     list(nn_trp_res_PC34_labels,
                                          trp_res_PC34_labels,
                                          mig_PC34_labels
                                     ))
# Secondary1

# create df for plotting traits

all_pc34_traits_df <- pc_cor_df %>%
  dplyr::filter(trait %in% c(all_PC34_labels,
                             mig_trp_res,
                             mig_nn_trp_res,
                             mig_PC34_label_fin,
                             trp_res_PC34_labels_fin,
                             nn_trp_res_PC34_labels_fin)) %>%
  
  dplyr::select(trait,
                PC3,
                PC4) %>%  
  mutate(migrant_trait = case_when(
    # traits shared by all
    trait %in% all_PC34_labels ~ "all",
    # traits migrants and tropical residents share
    trait %in% mig_trp_res ~ "mig & trp res",
    # traits migrants and non-tropical residents share
    trait %in% mig_nn_trp_res ~ "mig & nn-trp res",
    # traits only migrants have
    trait %in% mig_PC34_label_fin ~ "migrant",
    # traits only tropical residents have
    trait %in% trp_res_PC34_labels_fin ~ "tropical resident",
    # traits only non-tropical residents have
    trait %in% nn_trp_res_PC34_labels_fin ~ "non-tropical"))


    
# trait space pc12 plot ---------------------------------------------------
# global ------------------------------------------------------------------

# points are colored by species global distinctiveness

# plot
(pc12_g <- ggplot(pcoa_df,
                  aes(x = PC1,
                      y = PC2,
                      color = global_distinctiveness)) +
   geom_hline(yintercept = 0, alpha = 0.2) +
   geom_vline(xintercept = 0, alpha = 0.2) +
   geom_point(alpha = 1,
              size = .25)  +
   paletteer::scale_color_paletteer_c("viridis::turbo",
                                      direction = 1, 
                                      limits = c(0.05, 0.25),
                                      oob = scales::squish,
                                      name = expression(paste("Fdist" [S]))) +
   new_scale_color() +
   geom_segment(data = all_pc12_traits_df,
                aes(x = 0,
                    y = 0,
                    xend = PC1/4,
                    yend = PC2/4),
                inherit.aes = FALSE,
                arrow = arrow(length = unit(0.1,"cm"),
                              type = "closed",
                              ends = "last"),
                alpha = 1,
                lwd = .5,
                color = "black") +
   geom_label_repel(data = all_pc12_traits_df,
                    aes(x = PC1/4,
                        y = PC2/4,
                        label = trait,
                        color = migrant_trait,
                        fill = migrant_trait
                    ),
                    segment.size = 1,
                    segment.color = "black",
                    size = 6/.pt,
                    label.size = 0,             
                    label.padding = unit(0.1, "lines"),
                    box.padding = 0.15,
                    point.padding = 0.1,
                    force = 2,                 
                    max.overlaps = Inf,
                    min.segment.length = 0,
                    segment.size = 0.2,         
                    inherit.aes = FALSE) +
 
   scale_color_manual(values = c("white","black","black","black","black","black")) +
   new_scale_color() +
   scale_fill_manual(values = c(
     #all
     "black",
     
    
     "#8785B2FF",
     #migrant
     "#fed766",
     
     "#fe4a49",
     
     # "#85A3B2FF",

     # res,
     "#85B28AFF",
     
     "#fe4a49"
     )) +
   
   theme_classic(ink = "black",
                 paper = "white",
                 accent = "#3366FF") +
   labs(x = 'PC1 (38.2%)',
        y = 'PC2 (19.6%)',
        color = "",
        shape = "") +
   theme(
     axis.title.x = element_text(size = 7),
     axis.text.x = element_text(size = 7),
     axis.title.y = element_text(size = 7),
     axis.text.y = element_text(size = 7),
     legend.text = element_text(size = 7),
     legend.title = element_text(size = 7),
     legend.position = "none"))

# add marginal density
mig_cols <- c("#fed766",# migrant
              "#fe4a49",# non-tropical res
              "#009fb7" # tropical res
) 

marg_theme <- theme_void() + theme(legend.position = "none")

# top density (PC1)
(top <- ggplot(pcoa_df, 
              aes(x = PC1, 
                  color = migrant, 
                  fill = migrant)) +
  geom_density(alpha = 0.3, linewidth = 1) +
  scale_color_manual(values = mig_cols) +
  scale_fill_manual(values = mig_cols) +
  marg_theme)

# right density (PC2), flipped
(right <- ggplot(pcoa_df,
                aes(x = PC2,
                    color = migrant, 
                    fill = migrant)) +
  geom_density(alpha = 0.3, linewidth = 1) +
  scale_color_manual(values = mig_cols) +
  scale_fill_manual(values = mig_cols) +
  coord_flip() +
  marg_theme)

# add magrinal density to plot
(pc12_gII <- top + plot_spacer() + pc12_g + right +
  plot_layout(ncol = 2, widths = c(6, 1), heights = c(1,6)))


ggsave(plot = pc12_gII,
       "./chapter_1/figures/pc1.pdf",
       height = 90,
       width = 90,
       units =  "mm",
       dpi = 300)


# local -------------------------------------------------------------------

# plot
(pc12_l <- ggplot(pcoa_df,
                  aes(x = PC1,
                      y = PC2,
                      color = local_di)) +
   geom_hline(yintercept = 0, alpha = 0.2) +
   geom_vline(xintercept = 0, alpha = 0.2) +
   geom_point(alpha = 1,
              size = .25)  +
   paletteer::scale_color_paletteer_c("viridis::turbo",
                                      direction = 1, 
                                      limits = c(0.05, 0.25),
                                      oob = scales::squish,
                                      name = expression(paste("Fdist" [S]))) +
   new_scale_color() +
   geom_segment(data = all_pc12_traits_df,
                aes(x = 0,
                    y = 0,
                    xend = PC1/4,
                    yend = PC2/4),
                inherit.aes = FALSE,
                arrow = arrow(length = unit(0.1,"cm"),
                              type = "closed",
                              ends = "last"),
                alpha = 1,
                lwd = .5,
                color = "black") +
   geom_label_repel(data = all_pc12_traits_df,
                    aes(x = PC1/4,
                        y = PC2/4,
                        label = trait,
                        color = migrant_trait,
                        fill = migrant_trait
                    ),
                    segment.size = 1,
                    segment.color = "black",
                    size = 6/.pt,
                    label.size = 0,             
                    label.padding = unit(0.1, "lines"),
                    box.padding = 0.15,
                    point.padding = 0.1,
                    force = 2,                 
                    max.overlaps = Inf,
                    min.segment.length = 0,
                    segment.size = 0.2,         
                    inherit.aes = FALSE) +
   
   scale_color_manual(values = c("white","black","black","black","black","black")) +
   new_scale_color() +
   scale_fill_manual(values =  c(
     #all
     "black",
     
     
     "#8785B2FF",
     #migrant
     "#fed766",
     
     "#fe4a49",
     
     # "#85A3B2FF",
     
     # res,
     "#85B28AFF",
     
     "#fe4a49"
   )) +
   
   theme_classic(ink = "black",
                 paper = "white",
                 accent = "#3366FF") +
   labs(x = 'PC1 (38.2%)',
        y = 'PC2 (19.6%)',
        color = "",
        shape = "") +
   # xlim(-0.2,0.23) +
   theme(
     axis.title.x = element_text(size = 7),
     axis.text.x = element_text(size = 7),
     axis.title.y = element_text(size = 7),
     axis.text.y = element_text(size = 7),
     # legend.key.size = unit(.75, 'cm'), 
     legend.text = element_text(size = 7),
     legend.title = element_text(size = 7),
     legend.position = "none"))

# add magrinal density to plot
pc12_lII <- top + plot_spacer() + pc12_l + right +
  plot_layout(ncol = 2, widths = c(6, 1), heights = c(1, 6))

pc12_lII

ggsave(plot = pc12_lII,
       "./chapter_1/figures/pc12_l.pdf",
       height = 90,
       width = 90,
       units =  "mm",
       dpi = 300)

# trait space pc34 plot ---------------------------------------------------
# global ------------------------------------------------------------------

(pc34_g <- ggplot(pcoa_df,
                  aes(x = PC3,
                      y = PC4,
                      color = global_distinctiveness)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 1,
               size = .25)  +
    paletteer::scale_color_paletteer_c("viridis::turbo",
                                       direction = 1, 
                                       limits = c(0.05, 0.25),
                                       oob = scales::squish,
                                       name = expression(paste("Fdist" [S]))) + 
    new_scale_color() +
   geom_segment(data = all_pc34_traits_df,
                aes(x = 0,
                    y = 0,
                    xend = PC3/2.75,
                    yend = PC4/2.75),
                inherit.aes = FALSE,
                arrow = arrow(length = unit(0.1,"cm"),
                              type = "closed",
                              ends = "last"),
                alpha = 1,
                lwd = .5,
                color = "black") +
   geom_label_repel(data = all_pc34_traits_df,
                    aes(x = PC3/2.75,
                        y = PC4/2.75,
                        label = trait,
                        color = migrant_trait,
                        fill = migrant_trait
                    ),
                    segment.size = 1,
                    segment.color = "black",
                    size = 6/.pt,
                    label.size = 0,             
                    label.padding = unit(0.1, "lines"),
                    box.padding = 0.15,
                    point.padding = 0.1,
                    force = 2,                 
                    max.overlaps = Inf,
                    min.segment.length = 0,
                    segment.size = 0.2,         
                    inherit.aes = FALSE) +
   scale_color_manual(values = c("white","black","black")) +
   new_scale_color() +
   scale_fill_manual(values = c(
     # all
     "black",
     # mig and nn-trp res
     "#8785B2FF",
     # migrant
     "#fed766")) +
    theme_classic(ink = "black",
                  paper = "white",
                  accent = "#3366FF") +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    # xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 7),
          axis.text.x = element_text(size = 7),
          axis.title.y = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          legend.text = element_text(size = 7 ),
          legend.title = element_text(size = 7),
          legend.position = "none"))

# top density (PC3)
(top <- ggplot(pcoa_df, 
               aes(x = PC3, 
                   color = migrant, 
                   fill = migrant)) +
    geom_density(alpha = 0.3, linewidth = 1) +
    scale_color_manual(values = mig_cols) +
    scale_fill_manual(values = mig_cols) +
    marg_theme)

# right density (PC4), flipped
(right <- ggplot(pcoa_df,
                 aes(x = PC4,
                     color = migrant, 
                     fill = migrant)) +
    geom_density(alpha = 0.3, linewidth = 1) +
    scale_color_manual(values = mig_cols) +
    scale_fill_manual(values = mig_cols) +
    coord_flip() +
    marg_theme)

# add magrinal density to plot
pc34_gII <- top + plot_spacer() + pc34_g + right +
  plot_layout(ncol = 2, widths = c(6, 1), heights = c(1, 6))

pc34_gII

ggsave(plot = pc34_gII,
       "./chapter_1/figures/pc34_g.pdf",
       height = 90,
       width = 90,
       units =  "mm",
       dpi = 300)

# local -------------------------------------------------------------------

# points are colored by species local distinctiveness

(pc34_l <- ggplot(pcoa_df,
                  aes(x = PC3,
                      y = PC4,
                      color = local_di)) +
   geom_hline(yintercept = 0, alpha = 0.2) +
   geom_vline(xintercept = 0, alpha = 0.2) +
   geom_point(alpha = 1,
              size = .25)  +
   paletteer::scale_color_paletteer_c("viridis::turbo",
                                      direction = 1, 
                                      limits = c(0.05, 0.25),
                                      oob = scales::squish,
                                      name = expression(paste("Fdist" [S]))) + 
   new_scale_color() +
   geom_segment(data = all_pc34_traits_df,
                aes(x = 0,
                    y = 0,
                    xend = PC3/2.75,
                    yend = PC4/2.75),
                inherit.aes = FALSE,
                arrow = arrow(length = unit(0.1,"cm"),
                              type = "closed",
                              ends = "last"),
                alpha = 1,
                lwd = .5,
                color = "black") +
   geom_label_repel(data = all_pc34_traits_df,
                    aes(x = PC3/2.75,
                        y = PC4/2.75,
                        label = trait,
                        color = migrant_trait,
                        fill = migrant_trait
                    ),
                    segment.size = 1,
                    segment.color = "black",
                    size = 6/.pt,
                    label.size = 0,             
                    label.padding = unit(0.1, "lines"),
                    box.padding = 0.15,
                    point.padding = 0.1,
                    force = 2,                 
                    max.overlaps = Inf,
                    min.segment.length = 0,
                    segment.size = 0.2,         
                    inherit.aes = FALSE) +
   scale_color_manual(values = c("white","black","black")) +
   new_scale_color() +
   scale_fill_manual(values = c(
     # all
     "black",
     # mig and nn-trp res
     "#8785B2FF",
     # migrant
     "#fed766")) +
   theme_classic(ink = "black",
                 paper = "white",
                 accent = "#3366FF") +
   labs(x = 'PC3 (16.6%)',
        y = 'PC4 (11.0%)',
        color = "",
        shape = "") +
   # xlim(-0.2,0.23) +
   theme(axis.title.x = element_text(size = 7),
         axis.text.x = element_text(size = 7),
         axis.title.y = element_text(size = 7),
         axis.text.y = element_text(size = 7),
         legend.text = element_text(size = 7),
         legend.title = element_text(size = 7),
         legend.position = "bottom"))

# add magrinal density to plot
pc34_lII <- top + plot_spacer() + pc34_l + right +
  plot_layout(ncol = 2, widths = c(6, 1), heights = c(1, 6))

pc34_lII


ggsave(plot= pc34_lII,
       "./chapter_1/figures/pc34_test.svg",
       height = 90,
       width = 90,
       units =  "mm",
       dpi = 300)

# trait space plot --------------------------------------------------------


(trait_space <- grid.arrange(pc12_l,
                             pc34_l,
                             pc12_g,
                             pc34_g,
                             ncol = 2))


ggsave(plot= trait_space,
       "./chapter_1/figures/trait_space.png",
       height = 5.53,
       width = 7.22,
       units =  "in",
       dpi = 300)



# trait space plots -------------------------------------------------------
# morphological PC12 ------------------------------------------------------

# trait space plot for just the morphological traits along PC1 and PC2

# create df for plotting traits
trait_labels <- pc_cor_df %>%
  dplyr::select(trait,
                PC1,
                PC2)

# trait space with all labels
(tspace_pc12_morph <- ggplot(pcoa_df,
                             aes(x = PC1,
                                 y = PC2,
                                 color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC1,
                       y = PC2,
                       color = migrant),
                   method = "kde") +
    scale_color_manual(values = c(
      "#fed766",# migrant
      "#fe4a49",# non-tropical res
      "#009fb7" # tropical res
      )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[1:11,],
                 aes(x = 0,
                     y = 0,
                     xend = PC1/5,
                     yend = PC2/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[1:11,],
                     aes(x = PC1/5,
                         y = PC2/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1.5,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# add magrinal density to plot
(tspace_pc12_morphII <- top + plot_spacer() + tspace_pc12_morph + right +
  plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# diet PC12 ---------------------------------------------------------------

# trait space plot for just the diet traits along PC1 and PC2

# trait space with all labels
(tspace_pc12_diet <- ggplot(pcoa_df,
                            aes(x = PC1,
                                y = PC2,
                                color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC1,
                       y = PC2,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[12:18,],
                 aes(x = 0,
                     y = 0,
                     xend = PC1/5,
                     yend = PC2/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1) +
    geom_label_repel(data = pc_cor_df[12:18,],
                     aes(x = PC1/5,
                         y = PC2/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# add magrinal density to plot
(tspace_pc12_dietII <- top + plot_spacer() + tspace_pc12_diet + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))


# foraging PC12 -----------------------------------------------------------

# trait space plot for just the foraging traits along PC1 and PC2

(tspace_pc12_for <- ggplot(pcoa_df,
                           aes(x = PC1,
                               y = PC2,
                               color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC1,
                       y = PC2,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   ))  +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[19:25,],
                 aes(x = 0,
                     y = 0,
                     xend = PC1/5,
                     yend = PC2/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[19:25,],
                     aes(x = PC1/5,
                         y = PC2/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# add magrinal density to plot
(tspace_pc12_for <- top + plot_spacer() + tspace_pc12_for + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))


# life history PC12 -------------------------------------------------------

# trait space plot for just the life history traits along PC1 and PC2

(tspace_pc12_lh <- ggplot(pcoa_df,
                          aes(x = PC1,
                              y = PC2,
                              color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC1,
                       y = PC2,
                       color = migrant),
    method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[26:29,],
                 aes(x = 0,
                     y = 0,
                     xend = PC1/5,
                     yend = PC2/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[26:29,],
                     aes(x = PC1/5,
                         y = PC2/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 2,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# add magrinal density to plot
(tspace_pc12_lhII <- top + plot_spacer() + tspace_pc12_lh + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# morphological PC34 ------------------------------------------------------

# trait space plot for just the morphological traits along PC3 and PC4

# trait space with all labels
(tspace_pc34_morph <- ggplot(pcoa_df,
                             aes(x = PC3,
                                 y = PC4,
                                 color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC3,
                       y = PC4,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[1:11,],
                 aes(x = 0,
                     y = 0,
                     xend = PC3/5,
                     yend = PC4/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[1:11,],
                     aes(x = PC3/5,
                         y = PC4/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1.5,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 1) +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# add magrinal density to plot
(tspace_pc34_morphII <- top + plot_spacer() + tspace_pc34_morph + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# diet PC34 ---------------------------------------------------------------

# trait space plot for just the diet traits along PC3 and PC4

# trait space with all labels
(tspace_pc34_diet <- ggplot(pcoa_df,
                            aes(x = PC3,
                                y = PC4,
                                color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC3,
                       y = PC4,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[12:18,],
                 aes(x = 0,
                     y = 0,
                     xend = PC3/5,
                     yend = PC4/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[12:18,],
                     aes(x = PC3/5,
                         y = PC4/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1.5,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# add magrinal density to plot
(tspace_pc34_dietII <- top + plot_spacer() + tspace_pc34_diet + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# foraging PC34 -----------------------------------------------------------

# trait space plot for just the foraging traits along PC3 and PC4

(tspace_pc34_for <- ggplot(pcoa_df,
                           aes(x = PC3,
                               y = PC4,
                               color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC3,
                       y = PC4,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[19:25,],
                 aes(x = 0,
                     y = 0,
                     xend = PC3/5,
                     yend = PC4/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[19:25,],
                     aes(x = PC3/5,
                         y = PC4/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1.5,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# add magrinal density to plot
(tspace_pc34_forII <- top + plot_spacer() + tspace_pc34_for + right +
    plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# life history PC34 -------------------------------------------------------

# trait space plot for just the life history traits along PC3 and PC4

(tspace_pc34_lh <- ggplot(pcoa_df,
                          aes(x = PC3,
                              y = PC4,
                              color = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.5,
               size = 1) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.025,
               size = 1) +
    geom_hdr_lines(aes(x = PC3,
                       y = PC4,
                       color = migrant),
                   method = "kde") +
   scale_color_manual(values = c(
     "#fed766",# migrant
     "#fe4a49",# non-tropical res
     "#009fb7" # tropical res
   )) +
    # facet_wrap(nrow = 2,vars(migrant)) +
    new_scale_color() +
    geom_segment(data = pc_cor_df[26:29,],
                 aes(x = 0,
                     y = 0,
                     xend = PC3/5,
                     yend = PC4/5),
                 color = "black",
                 inherit.aes = FALSE,
                 alpha = 1,
                 lwd = 1.25) +
    geom_label_repel(data = pc_cor_df[26:29,],
                     aes(x = PC3/5,
                         y = PC4/5,
                         label = trait,
                         color = trait),
                     segment.size = 1,
                     size = 5,
                     box.padding = 1.5,
                     max.overlaps = Inf,
                     inherit.aes = FALSE) +
    theme_classic(base_size = 5) +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 17),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 17),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'),
          legend.text = element_text(size = 15,
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# add magrinal density to plot
# (tspace_pc34_lhII <- top + plot_spacer() + tspace_pc34_lh + right +
#     plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)))

# trait space plot supplemental -------------------------------------------


(tspace_morph <- grid.arrange(tspace_pc12_morph,
                              tspace_pc34_morph,
                              tspace_pc12_diet,
                              tspace_pc34_diet,
                              tspace_pc12_for,
                              tspace_pc34_for,
                              tspace_pc12_lh,
                              tspace_pc34_lh,
                              ncol = 2,
                              nrow = 4))
ggsave(plot= tspace_morph,
       "./chapter_1/figures/trait_space_groups.png",
       width = 15,
       height = 20)



# top orders and families in trait space ----------------------------------


# plot the position of species in the top non-passerine orders and passerine families in trait space

# orders with the highest difference were identified in the phylogenetic analysis R script

# orders where global distinct > local distinct
top_global <- c("Procellariiformes", # Seabirds
                "Phaethontiformes", # Tropicbird
                "Sphenisciformes" # Penguins
)

# orders where global distinct < local distinct
top_local <- c("Cathartiformes", # vultures
               "Apterygiformes", # kiwi
               "Gaviiformes", # loons
               "Eurypygiformes", # Sunbittern 
               "Strigiformes", # owls
               "Mesitornithiformes", # Mesite
               "Rheiformes" # Rhea
               )

# families where global distinct > local distinct
top_global_pass <- c("Rhagologidae",
                     "Neosittidae")

# families where global distinct < local distinct
top_local_pass <- c("Acanthisittidae",
                    "Mohouidae",
                    "Callaeidae",
                    "Estrildidae",
                    "Viduidae",
                    "Notiomystidae",
                    "Acrocephalidae",
                    "Corcoracidae")

pcoa_dfII <- pcoa_df %>%
  mutate(
    top_global = if_else(orders %in% top_global,orders,NA),
    top_local = if_else(orders %in% top_local,orders,NA),
    top_global_pass = if_else(family %in% top_global_pass,
                              family,NA),
    top_local_pass = if_else(family %in% top_local_pass,
                             family,NA))

# create data framw with top globally distinct orders
glob_ord <- pcoa_dfII %>% 
  dplyr::select(species,
                PC1,
                PC2,
                PC3,
                PC4,
                global_distinctiveness,
                top_global,
                migrant) %>% 
  na.omit()


# plot
(pc12_global_order <- ggplot(pcoa_dfII,
                             aes(x = PC1,
                                 y = PC2,
                                 # color = global_distinctiveness,
                                 shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point( 
      alpha = .55,
      size = 3) +
    new_scale_color() + 
    geom_point(data = glob_ord,
               aes(color = top_global),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# ggsave(plot = pc12_global_order,
#        "./chapter_1/figures/pc12_global_order.png",
#        width = 7,
#        height = 7)


# plot
(pc34_global_order <- ggplot(pcoa_df,
                             aes(x = PC3,
                                 y = PC4,
                                 shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() + 
    geom_point(data = glob_ord,
               aes(color = top_global),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# ggsave(plot = pc34_global_order,
#        "./chapter_1/figures/pc34_global_order.png",
#        width = 7,
#        height = 7)



(top_global_tspace <- grid.arrange(
  grobs = c(pc12_global_order,
            pc34_global_order),
  ncol = 2,
  padding = 10
))


ggsave(plot= top_global_tspace,
       "./chapter_1/figures/top_global_tspace.png",
       width = 8,
       height = 8)

# repeat for locally distinct orders

# create data frame for top locally distinct orders. this is used for coloring species points
loc_ord <- pcoa_dfII %>% 
  dplyr::select(species,
                PC1,
                PC2,
                PC3,
                PC4,
                local_di,
                top_local,
                migrant) %>% 
  na.omit()


# plot
(pc12_local_order <- ggplot(pcoa_dfII,
                            aes(x = PC1,
                                y = PC2,
                                # color = global_distinctiveness,
                                shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point( 
      alpha = .55,
      size = 3) +
    new_scale_color() + 
    geom_point(data = loc_ord,
               aes(color = top_local),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# plot
(pc34_local_order <- ggplot(pcoa_df,
                            aes(x = PC3,
                                y = PC4,
                                shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() + 
    geom_point(data = loc_ord,
               aes(color = top_local),
               alpha = 1,
               size = 3) +
    theme_classic() +
    
    theme_classic() +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# plot together
(top_local_tspace <- grid.arrange(pc12_local_order,
                                  pc34_local_order,
                                  ncol = 2,
                                  padding = 10))


(nonpass_tspace <- grid.arrange(top_local_tspace,
                                top_global_tspace,
                                nrow = 2,
                                padding = 10))

# save plot
ggsave(plot= nonpass_tspace,
       "./chapter_1/figures/nonpass_tspace.png",
       width = 8,
       height = 8)

# repeat for passerines


glob_pass <- pcoa_dfII %>% 
  dplyr::select(species,
                PC1,
                PC2,
                PC3,
                PC4,
                global_distinctiveness,
                top_global_pass,
                migrant) %>% 
  na.omit()

# plot
(pc12_global_pass <- ggplot(pcoa_df,
                            aes(x = PC1,
                                y = PC2,
                                shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() +
    geom_point(data = glob_pass,
               aes(color = top_global_pass),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# pc 3 and 4
(pc34_global_pass <- ggplot(pcoa_df,
                            aes(x = PC3,
                                y = PC4,
                                shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() +
    geom_point(data = glob_pass,
               aes(color = top_global_pass),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


(global_pass_tspace <- grid.arrange(pc12_global_pass,
                                    pc34_global_pass,
                                    ncol = 2,
                                    padding = 10))


# repeat for locally distinct passerines

# create data frame for coloring species
loc_pass <- pcoa_dfII %>% 
  dplyr::select(species,
                PC1,
                PC2,
                PC3,
                PC4,
                local_di,
                top_local_pass,
                migrant) %>% 
  na.omit()

# plot
(pc12_local_pass <- ggplot(pcoa_df,
                           aes(x = PC1,
                               y = PC2,
                               shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() +
    geom_point(data = loc_pass,
               aes(color = top_local_pass),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC1 (38.2%)',
         y = 'PC2 (19.6%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))


# plot pc 3 and 4
(pc34_local_pass <- ggplot(pcoa_df,
                           aes(x = PC3,
                               y = PC4,
                               shape = migrant)) +
    geom_hline(yintercept = 0, alpha = 0.2) +
    geom_vline(xintercept = 0, alpha = 0.2) +
    geom_point(alpha = 0.7,
               size = 3) +
    new_scale_color() +
    geom_point(data = loc_pass,
               aes(color = top_local_pass),
               alpha = 1,
               size = 3) +
    theme_classic() +
    labs(x = 'PC3 (16.6%)',
         y = 'PC4 (11.0%)',
         color = "",
         shape = "") +
    xlim(-0.2,0.23) +
    theme(axis.title.x = element_text(size = 20),
          axis.text.x = element_text(size = 14),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 14),
          legend.key.size = unit(1.5, 'cm'), 
          legend.text = element_text(size = 15, 
                                     hjust = 0.5 ),
          legend.title = element_text(size = 20),
          legend.position = "none"))

# combine plots
(local_pass_tspace <- grid.arrange(pc12_local_pass,
                                   pc34_local_pass,
                                   ncol = 2,
                                   padding = 10))


(pass_tspace <- grid.arrange(global_pass_tspace,
                             local_pass_tspace,
                             nrow = 2,
                             padding = 10))
 
# save plot
ggsave(plot= pass_tspace,
      "./chapter_1/figures/pass_tspace.png",
      width = 8,
      height = 8)