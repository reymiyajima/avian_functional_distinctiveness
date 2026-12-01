# R code to impute trait data.


# libraries ---------------------------------------------------------------

# Data manipulation
library(dplyr)

# Packages to work with phylogenetic data
library(ape)
library(phytools)

# For missing data
library(missRanger)
library(mice)
library(naniar)
library(tidyverse)

# Visualization
library(ggplot2)
library(cowplot)

# Misc
library(janitor)
library(tictoc)
library(terra)

set.seed(4)

# Data --------------------------------------------------------------------

# Load in trait data with missing values. This is created in 01_taxonomy_standardization.R. 

missing_trait_data_df <- read.csv("./chapter_1/data/trait_data/final_trait_dataframes/functional_traits_na_final.csv")

# Load in SAviTraits database. This will be used to impute diet data.

savitraits <- read.csv("./chapter_1/data/trait_data/SAviTraits_database/database-files-v1.0/SAviTraits_1-0_1.csv") %>% 
  mutate(Species_Scientific_Name = str_replace(Species_Scientific_Name, " ", "_"))

# Load in SAviTraits database crosswalk. This will be used to updated the Jetz 2012 phylogeny.

savi_crosswalk <- read.csv("./chapter_1/data/trait_data/SAviTraits_database/database-files-v1.0/SAviTraits_1-0_3.csv")

# Load in phylogenies. These use the Hackett back bone.

birdphylo <- read.nexus("./chapter_1/data/phylogenetic_data/full_trees/output.nex")

# Diet imputation ---------------------------------------------------------

# Savitraits has diet data for every bird species broken up by month. The methodology to collect these data is the same as the Wilman et al 2014 EltonTraits database. To fill in diet data for the 960 missing bird species, I will average across months to get the diet mean proportions for each diet category.

diet_average <- savitraits %>%   #taking the average of each row
  select('Jan',
         'Feb',
         'Mar',
         'Apr',
         'May',
         'Jun',
         'Jul',
         'Aug',
         'Sep',
         'Oct',
         'Nov',
         'Dec') %>%
  rowMeans()

# Adding the averages as a new column. From savi traits, I am only selecting the average, diet categories and named as these I will merge these values with the main traits data frame.

savi_ave_data <- savitraits %>%
  add_column(average = diet_average) %>%
  select('Species_Scientific_Name',
         'Diet_Sub_Cat',
         'average') %>% 
  # Changing data from long to wide format to match the original trait dataframe.
  pivot_wider(names_from = Diet_Sub_Cat, 
              values_from = average)  %>% 
  # Renaming the column so they have same the names as the original trait dataframe.
  rename('scientific_name' = 'Species_Scientific_Name',
         'diet_inv' = 'Invertebrate',
         'diet_vend' = 'Ectotherms',
         'diet_vect' = 'Endotherms'	,
         'diet_vfish'	= 'Fish',
         'diet_vunk' = 'Unknown',
         'diet_scav' =	'Scavenger',
         'diet_fruit' = 'Fruit',
         'diet_nect'	= 'Nectar',
         'diet_seed' = 'Seed',
         'diet_plant_o' = 'Other') 

####
# Replace missing values. #
####

# Fill in the missing diet data with the averages from SAviTraits.

missing_diet <- missing_trait_data_df %>% 
  select(scientific_name,
         starts_with('diet_')) %>% 
  mutate_at(vars(matches('diet_')), 
            as.numeric) %>% 
  filter_all(any_vars(is.na(.))) %>% 
  rows_update(savi_ave_data,
              by = 'scientific_name',
              unmatched = "ignore")

# Identify names that need to be changed to Clements 2022

name_changes <- missing_diet %>%
  filter_all(any_vars(is.na(.))) %>% 
  mutate(scientific_name = str_replace(scientific_name, "_", " ")) %>% 
  arrange(scientific_name)

# Updating names to clem 22

final_name_correct <- savi_crosswalk %>% 
  rownames_to_column() %>% 
  pivot_longer(-rowname) %>% 
  filter(any(name_changes$scientific_name %in% value), 
         .by = rowname) %>%
  pivot_wider(id_cols = rowname, 
              names_from = name, 
              values_from = value) %>%
  select(-'rowname') %>% 
  arrange(eBird_Clements_v2022) 

corrected_names <- final_name_correct$eBird_Clements_v2022 %>% 
  str_replace(" ", "_")

# Subset to names only needed

savi_filtered <- savi_ave_data %>% 
  filter(scientific_name %in% corrected_names) %>% 
  arrange(scientific_name) %>%
  separate(scientific_name, c('genus', 
                              'species'),
           sep = '_') 

name_changesII <- name_changes %>%
  separate(scientific_name, c('genus',
                              'species'),
           sep = ' ') 

# Replace all missing diets. This dataframe will be used to join to other data later.

updated_diet <- name_changesII %>% 
  rows_update(savi_filtered,
              by = 'species', 
              unmatched = 'ignore') %>% 
  unite(scientific_name, 
        genus:species,
        sep='_')

missing_diet_final <- missing_diet %>% 
  rows_update(updated_diet, 
              by = 'scientific_name', 
              unmatched = 'ignore') %>% 
  unique()

# Adding the diets back into the other ~10,000 birds.

diet_traits_imputed <- missing_trait_data_df %>% 
  select('scientific_name',
         starts_with('diet_')) %>% 
  mutate_at(vars(matches('diet_')), 
            as.numeric) %>% 
  rows_update(missing_diet_final, 
              by = 'scientific_name', 
              unmatched = 'ignore') %>% 
  unique()

# Subset original dataframe and join the imputed diet data back with the other trait data.

avo_traits <- missing_trait_data_df %>% 
  select(1:12) %>% 
  distinct()

other_traits <- missing_trait_data_df %>% 
  select('scientific_name',
         23:53) %>% 
  distinct()

# Dataframe to be imputed.

traits_na_df <- avo_traits %>% 
  left_join(diet_traits_imputed,
            by = 'scientific_name', 
            relationship = 'one-to-one') %>% 
  left_join(other_traits,  
            by = 'scientific_name',
            relationship = 'one-to-one') %>% 
  unique()

# Phylogeny ---------------------------------------------------------------

# In this section, phylogenies will have their taxonomy updated to match the trait dataframe and phylogentic eigen vectors will be created to aid the imputation process.

# First, pick 100 random trees.

random_trees <- sample(birdphylo,
                       100, 
                       replace = FALSE)

# Extract names from a tree to identify which names are different in the distribution of trees.

tree_IV <- random_trees[[4]] # select a tree
tip_names <- tree_IV$tip.label %>% 
  str_replace("_", " ") 


# Find the names in the phylogeny that are not in the SAviTraits crosswalk.

missing_phylo_names_df <- setdiff(tip_names,
                                  savi_crosswalk$BirdLife_v3) %>%
  as.data.frame() %>%
  rename('BirdLife_v3' = '.') %>% # add a duplicate column to bind on later
  mutate(eBird_Clements_v2022 = BirdLife_v3) #74 names not in the savitraits crosswalk

# Create a new crosswalk that updates the old names,

crosswalk_df <- savi_crosswalk %>%
  select('eBird_Clements_v2022',
         'BirdLife_v3') %>%
  subset(BirdLife_v3 %in% tip_names) %>% 
  distinct(BirdLife_v3,
           .keep_all = TRUE) %>% 
  arrange(BirdLife_v3)

# Create a character vector with the new names.

updated_phylo_names_vect <- crosswalk_df$eBird_Clements_v2022 %>% 
  str_replace(" ", "_")

# Identify which names in clem 22 are not in from the trait matrix 
name_diff <- dplyr::setdiff(updated_phylo_names_vect,
                            traits_na_df$scientific_name) %>%
  as.data.frame() %>%
  rename('old_name' = '.')

# These will need to be updated to clem 23
# write.csv(name_diff,
#           file = "phylo_data/phylo_name_diff.csv",
#           row.names = FALSE)

# Read in names in the tree that are different from the trait matrix.

phylo_name_diff <- read.csv("./chapter_1/data/phylogenetic_data/phylo_name_diff.csv") %>% 
  mutate(new_name = str_replace(new_name, " ", "_")) %>% 
  filter(subspecies == FALSE) %>% 
  rename(eBird_Clements_v2022 = 'old_name')

# check <- setdiff(name_diff$old_name,phylo_name_diff$eBird_Clements_v2022) # these ten species are species groups

# Create an updated dataframe for the phylogeny's taxa.

updated_phlyo_names_df <- crosswalk_df %>% 
  mutate(eBird_Clements_v2022 = str_replace(eBird_Clements_v2022, " ", "_")) %>% 
  left_join(phylo_name_diff, by = 'eBird_Clements_v2022') %>% 
  mutate(new_name = coalesce(new_name, eBird_Clements_v2022)) %>% 
  mutate(BirdLife_v3 = str_replace(BirdLife_v3, " ", "_"))

# Some species may have been originally split, but are now not in the new taxonomy inducing duplicates in the phylogeny when there really isn't. 

# Find number of duplicates.

duplicated_species <- updated_phlyo_names_df %>% 
  select(BirdLife_v3,
         new_name) %>% 
  filter(new_name %in% new_name[duplicated(new_name)])

# Get species old name

updated_phlyo_names_df$suffix <- str_extract(updated_phlyo_names_df$BirdLife_v3, "(?<=_)\\w+$")

# Remove duplicates

duplicated_species_rm <- updated_phlyo_names_df %>% 
  select(BirdLife_v3,
         new_name) %>% 
  filter(new_name %in% new_name[duplicated(new_name)]) %>%
  arrange(new_name) %>% 
  mutate(suffix = str_extract(BirdLife_v3,
                              "(?<=_)\\w+$")) %>% 
  separate(new_name, c("genera", "species"), "_") %>% 
  filter(suffix %in% species) %>% 
  unite("new_name", c(genera, species), sep = "_") 


# export and fix
# write.csv(duplicated_species_rm,
#           row.names = FALSE,
#           "./chapter_1/data/phylogenetic_data/duplicated_species_rm.csv")

duplicated_species_rm <- read.csv("./chapter_1/data/phylogenetic_data/duplicated_species_rm.csv") %>% 
  na.omit()

# Identify which names in the og phylo are not in the SAviTraits crosswalk. These will need to be removed.

drop <- dplyr::setdiff(tip_names,
                       savi_crosswalk$BirdLife_v3) %>% 
  str_replace(" ","_") # 74

# Identify which species that were split in the original dataframe.

dropII <- dplyr::setdiff(duplicated_species$BirdLife_v3,
                         duplicated_species_rm$BirdLife_v3) %>% 
  str_replace(" ","_") # 294

# Create a vector with species we need to remove.

names_drop <- unique(c(drop,dropII)) #368

updated_phlyo_names_new_df <- updated_phlyo_names_df %>% 
  filter(!BirdLife_v3 %in% names_drop) #9625

# Are all names in the phylogeny in the trait matrix?
all(updated_phlyo_names_new_df$new_name %in% traits_na_df$scientific_name) # false

# What new names in the phylogeney are not in the trait matrix?
not_in_trait <- dplyr::setdiff(updated_phlyo_names_new_df$new_name,
                               traits_na_df$scientific_name)  # remove these

names_drop_fin <- c(names_drop,not_in_trait) # 380 names to drop

updated_phlyo_names_fin <- updated_phlyo_names_new_df %>% 
  filter(!BirdLife_v3 %in% names_drop_fin) %>% 
  filter(!new_name %in% names_drop_fin) 

# Again, are all names in the phylogeny in the trait matrix?
all(updated_phlyo_names_fin$new_name %in% traits_na_df$scientific_name) # true

# Are all names in the phylogeny in the original phylogeny?
all(updated_phlyo_names_fin$BirdLife_v3 %in% tree_IV$tip.label) # true

# Prune trees and update phylogeny

# Create a list to store pruned trees

updated_random_trees <- list()
old_names <- c(updated_phlyo_names_fin$BirdLife_v3,
               "Megalurulus_mariei",
               "Phaeomyias_murina")
new_tip_names <- c(updated_phlyo_names_fin$new_name,
                   "Cincloramphus_mariei",
                   "Nesotriccus_murina")

# Drop species from trees

tic()
for (i in 1:length(random_trees)) {
  
  pruned_tree <- drop.tip(random_trees[[i]],
                          names_drop_fin) 
  
  
  names <- new_tip_names[match(pruned_tree$tip.label,
                               old_names)]  # get the new names in order of old names 
  
  pruned_tree$tip.label <- names # update the names
  
  pruned_tree_fin <- drop.tip(pruned_tree,
                              c("Nesotriccus_murina",
                                "Cincloramphus_mariei"))
  
  updated_random_trees[[i]] <- pruned_tree_fin # store updated tree in the new list
  
}
toc() # takes ~1 sec

test_tr <- updated_random_trees[[1]]

# are all names in phylo in trait mat? 
# all(test_tr$tip.label %in% traits_na_df$scientific_name) # True

# Find the species in the the trait matrix that are not in the phylogeny

not_in_phylo <- dplyr::setdiff(traits_na_df$scientific_name,
                               test_tr$tip.label) # 1045

# Find number of duplicates
# duplicated_species <- as.data.frame(test_names[duplicated(test_names)]) # this was from before when I had to export.

# Add these species to the phylogeny
trees_final <- list() # create a list to store new trees

tic()
for (i in  1:length(updated_random_trees)) {
  
  tree_i <- updated_random_trees[[i]] # pull out trees one by one
  
  for (j in 1:length(not_in_phylo)) {
    # add species to the phylogeny
    tree_i <- add.species.to.genus(tree_i,
                                   not_in_phylo[[j]],
                                   where = "root")
  }
  
  trees_final[[i]] <- tree_i # store tree
  
}
beepr::beep() #takes ~6 hours...
toc()

# Are all names in phylo in trait mat?
# all(tree_i$tip.label %in% traits_na_df$scientific_name) #true

# Save these because I don't want to wait 6 hours to run this again in case my computer crashes.
# saveRDS(trees_final,
#         file= "./chapter_1/data/phylogenetic_data/phylo_trees_final.rds")
# 

trees_final <- readRDS(file= "./chapter_1/data/phylogenetic_data/phylo_trees_final.rds")

# Extract the evolutionary distances among species for each tree
tic()
for (i in 1:100){
  phylo_dist <- cophenetic(trees_final[[i]])
  saveRDS(phylo_dist,
          file=paste0("./chapter_1/data/phylogenetic_data/phylo_dist_full/phylo_dist_",i,".rds"))
  
}
toc()
beepr::beep() #takes 55 minutes

# Read in distances and extract the first 10 eigen vectors
tic()
for (i in 1:100){
  phylo_dist <- readRDS(file=paste0("./chapter_1/data/phylogenetic_data/phylo_dist_full/phylo_dist_",i,".rds"))
  
  phylo_pcoa <- cmdscale(phylo_dist, k = 10) 
  
  saveRDS(phylo_pcoa,
          file=paste0("./chapter_1/data/phylogenetic_data/phylo_pcoa/phylo_pcoa_",i,".rds"))
}
toc()
beepr::beep() #takes 10 hours on the OSC

# Average out the scores for each 100 PCoAs

pcoas <- list()
eigen_vectors <- list()

for (i in 1:100){
  phylo_pcoa_i <- readRDS(file=paste0("./chapter_1/data/phylogenetic_data/phylo_pcoa/phylo_pcoa_",i,".rds")) # read in pcoa outputs
  
  pcoas[[i]] <- phylo_pcoa_i[order(row.names(phylo_pcoa_i)),] 
  
  for (j in 1:10) {
    eigen_vectors_i <- lapply(pcoas, function(x) x[, j]) # select each eigen vector for each 100 pcoas
    eigen_vectors_i_ave <- do.call(cbind, eigen_vectors_i) %>% # average out the pc scores
      rowMeans()
    eigen_vectors[[j]] <- eigen_vectors_i_ave # store in a list
  }
}

# Turn list into a dataframe.

phylo_eigen_vect <- do.call(cbind, eigen_vectors) %>% 
  as.data.frame()

# Find names in the trait mat that are not in the phlyo
phylo_names <- rownames(phylo_eigen_vect)
trait_names <- traits_na_df$scientific_name

# Filter these names out
name_drop <- setdiff(trait_names,phylo_names)

traits_na_df_final <- traits_na_df %>% 
  filter(!scientific_name %in% name_drop) %>% 
  select(-starts_with("nest_"),
         -c(parasite,
            mound)) # remove nesting traits because we don't use these

# Double chack to make sure all names in phylo are in trait mat and vice versa
# all(phylo_names %in% traits_na_df_final$scientific_name) # TRUE
# all(traits_na_df_final$scientific_name %in% phylo_names) # TRUE
# all(traits_na_df_final$scientific_name == rownames(phylo_eigen_vect)) # In the same order

order_vector <- traits_na_df_final$scientific_name

# Reorder the data frame
phylo_names_ord <- phylo_eigen_vect[order(match(rownames(phylo_eigen_vect), order_vector)), , drop = FALSE]

# all(traits_na_df_final$scientific_name == rownames(phylo_names)) # In the same order

# Bind on phylo eigen vectors

traits_na_df_final <- traits_na_df_final %>% 
  cbind(phylo_names_ord) %>% 
  rename(phylo_1 = V1,
         phylo_2 = V2,
         phylo_3 = V3,
         phylo_4 = V4,
         phylo_5 = V5,
         phylo_6 = V6,
         phylo_7 = V7,
         phylo_8 = V8,
         phylo_9 = V9,
         phylo_10 = V10) %>% 
  select(-scientific_name)

str(traits_na_df_final)

# export 
write.csv(traits_na_df_final,
          file = "./chapter_1/data/trait_data/final_trait_dataframes/traits_na_df_final.csv")


# Imputation --------------------------------------------------------------

# Read in a raster. These are a created in 03_raster_prep_final.R has the final names used in all analysis.

ja_rast <- rast("./chapter_1/data/output/new_range_rasters/standardized_rasters_final_set/ja_standardized_rasters_final.tif")


# Read final trait data with phyloeigen vectors.

traits_na_df_final <- read.csv("./chapter_1/data/trait_data/final_trait_dataframes/traits_na_df_final.csv") %>% 
  filter(X %in% names(ja_rast))

# Number species with missing data.
traits_na_df_final_no_phy <- traits_na_df_final %>% 
  dplyr::select(-contains("phylo_")) %>% 
  filter(X %in% names(ja_rast))

missing_any <- traits_na_df_final_no_phy %>%
  filter(!complete.cases(.)) %>%
  select(X)

# Test whether data are MCAR.

mcar_test(traits_na_df_final_no_phy) # < 0.05, reject the null. Data are not mcar

tic()
traits_impute_final <- missRanger(traits_na_df_final, 
                                  verbose = 1, 
                                  num.trees = 100,
                                  pmm.k = 10,
                                  keep_forests = TRUE,
                                  case.weights = rowSums(!is.na(traits_na_df_final)))
toc() # takes 74.896 sec

# mean oob 0.1413608

traits_impute_final_df <- traits_impute_final$data

# export data
write.csv(traits_impute_final_df,'chapter_1/data/trait_data/final_trait_dataframes/traits_impute_final_df.csv')

# Validation analysis  ---------------------------------------------------

# First subset the orignal dataframe to include species with complete trait info.

og_complete_trait <- traits_na_df_final %>% 
  dplyr::rename("scientific_name" = "X") %>%
  dplyr::select(-contains("phylo_"),
                - "scientific_name") %>% 
  # Include data with only complete trait info
  filter(complete.cases(.))

# Get phylo info to bind on later
phylo_info <- traits_na_df_final %>% 
  # include data with only complete trait info
  filter(complete.cases(.)) %>% 
  # select phylo info
  dplyr::select(contains("phylo_")) 

# create a vector with diff props of missingness
miss_prop <- c(0.10,0.25,0.50,0.75)

# List to hold new mar dataframes
mar_df_ls <- list()
mar_og_val_ls <- list()

# Loop through the different missing proportion vectors and simulate missingness patterns 

for (i in 1:length(miss_prop)) { 
  
  mar_df_ls[[i]] <- ampute(og_complete_trait, 
                           mech = "MAR",
                           prop = miss_prop[[i]],
                           patterns = )$amp 
  
  # Find the na positions in the dataframe
  na_ind <- which(is.na(mar_df_ls[[i]]),
                  arr.ind = TRUE)
  
  # Get the og values where the new na positions
  mar_og_val_ls[[i]] <- data.frame(
    trait = colnames(og_complete_trait)[na_ind[, "col"]],
    og_val = og_complete_trait[na_ind])
}

# Add back phylo info for imputation process
mar_df_ls_phylo <- lapply(mar_df_ls, 
                          function(x) cbind(x, phylo_info))

# Impute each simulated data frame with the original method

# List to hold new imputed dataframes
mar_impute_ls <- list()

for (i in 1:length(miss_prop)) {
  
  # Find the na positions in the dataframe
  na_ind <- which(is.na(mar_df_ls[[i]]),
                  arr.ind = TRUE)
  
  # Get the impute values where the new na positions
  mar_impute_ls[[i]] <- mar_og_val_ls[[i]] %>% 
    dplyr::mutate(impute_val = missRanger(mar_df_ls_phylo[[i]], 
                                          verbose = 1, 
                                          num.trees = 100,
                                          pmm.k = 10,
                                          keep_forests = TRUE,
                                          case.weights = rowSums(!is.na(mar_df_ls[[i]])))$data[na_ind],
                  abs_diff = abs(og_val - impute_val),
                  prop_miss = miss_prop[[i]]) 
}

# Turn list into a dataframe
mar_impute_df <- do.call(rbind,
                         mar_impute_ls)



# Calculate rmse with phylo info

for (i in 1:length(miss_prop)) {
  
  ten <- mar_impute_df %>% 
    dplyr::filter(prop_miss == miss_prop[[i]])
  
  print(sqrt(mean((ten$og_val - ten$impute_val)^2,
                  na.rm = TRUE)))
  
}


# Missing not at random

# List to hold new mar dataframes
mnar_df_ls <- list()
mnar_og_val_ls <- list()

# Loop through the different missing proportion vectors and simulate missingness patterns 

for (i in 1:length(miss_prop)) { 
  
  mnar_df_ls[[i]] <- ampute(og_complete_trait, 
                           mech = "MNAR",
                           prop = miss_prop[[i]],
                           patterns = )$amp 
  
  # Find the na positions in the dataframe
  na_ind <- which(is.na(mnar_df_ls[[i]]),
                  arr.ind = TRUE)
  
  # Get the og values where the new na positions
  mnar_og_val_ls[[i]] <- data.frame(
    trait = colnames(og_complete_trait)[na_ind[, "col"]],
    og_val = og_complete_trait[na_ind])
}

# Add back phylo info for imputation process
mnar_df_ls_phylo <- lapply(mnar_df_ls, 
                          function(x) cbind(x, phylo_info))

# Impute each simulated data frame with the original method

# List to hold new imputed dataframes
mnar_impute_ls <- list()

for (i in 1:length(miss_prop)) {
  
  # Find the na positions in the dataframe
  na_ind <- which(is.na(mnar_df_ls[[i]]),
                  arr.ind = TRUE)
  
  # Get the impute values where the new na positions
  mnar_impute_ls[[i]] <- mnar_og_val_ls[[i]] %>% 
    dplyr::mutate(impute_val = missRanger(mnar_df_ls_phylo[[i]], 
                                          verbose = 1, 
                                          num.trees = 100,
                                          pmm.k = 10,
                                          keep_forests = TRUE,
                                          case.weights = rowSums(!is.na(mnar_df_ls[[i]])))$data[na_ind],
                  abs_diff = abs(og_val - impute_val),
                  prop_miss = miss_prop[[i]]) 
}

# Turn list into a dataframe
mnar_impute_df <- do.call(rbind,
                         mnar_impute_ls)


# Calculate rmse with phylo info

for (i in 1:length(miss_prop)) {
  
  ten <- mnar_impute_df %>% 
    dplyr::filter(prop_miss == miss_prop[[i]])
  
  print(sqrt(mean((ten$og_val - ten$impute_val)^2,
                  na.rm = TRUE)))
  
}


# plot --------------------------------------------------------------------


(mar_plot <- ggplot(mar_impute_df, 
       aes(x = impute_val,
           y = og_val)) + 
  geom_point() +
  geom_abline(slope = 1,
              intercept = 0,
              linetype = "dashed",
              color = "red") +
  labs(x = expression(paste("Imputed trait values with phylogentic information")),
       y = expression(paste("Raw values")),
       title = '') +
  theme_bw() + 
  theme(legend.position = "right")+
  facet_wrap(~ prop_miss,
             labeller = as_labeller(
               c(`0.1` = "10% missing | RMSE = 168.56",
                 `0.25` = "25% missing | RMSE = 113.31",
                 `0.5` = "50% missing | RMSE = 221.16",
                 `0.75` = "75% missing | RMSE = 139.00"))) +
    ggtitle("Missing At Random"))


(mnar_plot <- ggplot(mnar_impute_df, 
                    aes(x = impute_val,
                        y = og_val)) + 
    geom_point() +
    geom_abline(slope = 1,
                intercept = 0,
                linetype = "dashed",
                color = "red") +
    labs(x = expression(paste("Imputed trait values with phylogentic information")),
         y = expression(paste("Raw values")),
         title = '') +
    theme_bw() + 
    theme(legend.position = "right")+
    facet_wrap(~ prop_miss,
               labeller = as_labeller(
                 c(`0.1` = "10% missing | RMSE = 172.38",
                   `0.25` = "25% missing | RMSE = 98.39",
                   `0.5` = "50% missing | RMSE = 172.62",
                   `0.75` = "75% missing | RMSE = 81.40"))) +
    ggtitle("Missing Not At Random"))



test <- traits_na_df_final %>% 
  dplyr::rename("scientific_name" = "X") %>%
  dplyr::select(-contains("phylo_"),
                - "scientific_name")

na_counts <- data.frame(
  trait = names(test),
  n_na   = colSums(is.na(test)),
  row.names = NULL
)

(na_plot <- ggplot(na_counts, aes(x = factor(trait, levels = unique(trait)), y = n_na)) +
  geom_col() +
  labs(x = "trait",
       y = "NA count") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)))

# plot everything together

(top <- plot_grid(mnar_plot,
                 mar_plot, 
                 ncol = 2,
                 labels = c("A","B")))

(imp_plot <- plot_grid(top,
          na_plot, 
          ncol = 1,
          labels = c("A","C")))

ggsave(plot = imp_plot,
       "./chapter_1/figures/mean_df_ldist_map.png",
       width = 14, 
       height = 12,
       dpi = 300)

