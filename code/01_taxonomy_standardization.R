# This script contains R code to update all functional trait databases to the 2023 Clements taxonomy. Note: Nest traits are included in our initial functional trait dataframe; however, due to computational limits during the Gower's distance calculation, these traits were ultimately omitted.  

# Basic data manipulation
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

# Column name cleaning
library(janitor)


# Data --------------------------------------------------------------------

# Read in the Clements taxonomic check list.

Clements_v20233 <- read.csv("chapter_1/data/trait_data/Clements-v2023-October-2023.csv") %>% 
  clean_names() %>%
  dplyr::mutate(scientific_name = str_replace(scientific_name, " ", "_")) %>% 
  filter(category == 'species')

# Read in the SAvitrait databse taxomonic cross walk. This will be used later...

SAviTraits <- read.csv("chapter_1/data/trait_data/SAviTraits_database/database-files-v1.0/SAviTraits_1-0_3.csv") 

NestTraits <- read.csv("chapter_1/data/trait_data/Bird Nest Traits Database/NestTrait_v2.csv") %>%
  clean_names() %>%
  dplyr::mutate(scientific_name = str_replace(scientific_name, " ", "_")) %>%
  select(c('scientific_name', 8:27))

# Read in the morphological traits from avonet.

AVONET2_eBird <- read.csv("chapter_1/data/trait_data/avonet/ELEData/TraitData/AVONET2_eBird.csv") %>% 
  clean_names() %>%
  dplyr::mutate(species2 = str_replace(species2, " ", "_")) %>%
  rename(scientific_name = species2) %>%
  select(c('scientific_name', 10:20))


# Read in the diet, foraging, nocturnal, and pelagic specialization traits from Eltontraits.

elton <- read.csv("chapter_1/data/trait_data/elton_traits/BirdFuncDat.csv") %>% 
  clean_names() %>%
  rename(scientific_name = scientific) %>% 
  dplyr::mutate(scientific_name = str_replace(scientific_name, " ", "_"))  %>% 
  select(c('scientific_name', 
           starts_with(c('diet',
                         'for',
                         'pelagic',
                         'nocturnal'))))

# Read in the clutch size trait from Amniote.

Amniote_Database_Aug_2015 <- read.csv("chapter_1/data/trait_data/Myhrvold/Data_Files/Amniote_Database_Aug_2015.csv") %>% 
  clean_names()

# Read in the generation length information from Bird 2020.

bird_generation_length <- read.csv("chapter_1/data/trait_data/bird/bird_generation_length.csv") %>% 
  clean_names() %>%
  dplyr::mutate(scientific_name = str_replace(scientific_name, " ", "_"))


# Data prep ---------------------------------------------------------------

# Getting the names of species in clements 2023 list

clements_names <- unique(Clements_v20233$scientific_name) #1107 names

# Getting the number of names in each database

avonet_names <- unique(AVONET2_eBird$scientific_name) #10661 names

elton_names <- unique(elton$scientific) #9994 names

bird_names <- unique(bird_generation_length$scientific_name) #11126

# For Amniote, filter out mammals and create a new column with scientific names.

Amniote <- Amniote_Database_Aug_2015 %>%
  unite(scientific_name, c(genus,species)) %>% 
  dplyr::filter(class == "Aves")

amniote_names <- unique(Amniote$scientific_name) #9802 names

nest_names <- unique(NestTraits$scientific_name) #11158

# Names of all the species in each dataframe. These do not use the 2023 Clements taxonomy.

old_names_all_df <- unique(c(avonet_names,
                             elton_names,
                             amniote_names,
                             bird_names,
                             nest_names)) 

# Identifying missing species ---------------------------------------------

# For each database, identifying what current names that are present Clements 2023 list.

avonet_inter <- intersect(clements_names, 
                  avonet_names) #10349 names are in both

elton_inter <- intersect(clements_names, 
                  elton_names) #7855 names are in both

amniote_inter <- intersect(clements_names, 
                  amniote_names) #8605 names are in both

bird_inter <- intersect(clements_names, 
                  bird_names) #9942 names are in both

nest_inter <- intersect(clements_names,
                  nest_names) #9987 names are in both

# Now identifying species in each database that are not in the Clements 2023 list.

avonet_diff <- setdiff(avonet_names, 
                clements_names) #312 species in avonet are not in clements 2023

elton_diff <- setdiff(elton_names, 
                  clements_names) #2139 species in elton are not in clements 2023

amniote_diff <- setdiff(amniote_names, 
                  clements_names) #1197 species in amniote are not in clements 2023

bird_diff <- setdiff(bird_names, 
                  clements_names) #1184 species in bird are not in clements 2023

nest_diff <- setdiff(nest_names,
                  clements_names) #1171 species in nest are not in clements 2023

names_not_in_clem <- unique(c(avonet_diff,
                              elton_diff,
                              amniote_diff,
                              bird_diff,
                              nest_diff)) # In total there are 3201 names not in Clements 2023.



# Create a dataframe using the Clements 2023 taxonomic list and the names that need to be changed.

max_ln <- max(c(length(clements_names), 
                length(names_not_in_clem))) # an integer that match the Clements length.

trait_taxonomy <- data.frame(
  # Column with Clements 2023 names
  clements_2023 = c(clements_names,
                    rep(NA, max_ln - length(clements_names))),
  # Column with names that need to be changed
  species_not_in_clem = c(names_not_in_clem,
                          rep(NA, max_ln - length(names_not_in_clem)))) 

# A final dataframe with the Clements 2023 names and the names to be changed. This filters out extinct species.

trait_taxonomy_final_na <- cbind(trait_taxonomy,
                                 Clements_v20233) %>% 
  dplyr::select(c('species_code',
                  'taxon_concept_id',
                  'category',
                  'extinct',
                  'clements_2023',
                  'species_not_in_clem')) %>% 
  dplyr::mutate_if(is.integer, ~replace(., is.na(.), 0)) %>% 
  dplyr::filter(extinct == '0') 

# Identify the names that specifically need to be changed

trait_taxonomy_diff <- trait_taxonomy_final_na %>% 
  dplyr::select('species_not_in_clem') %>% 
  na.omit(.) %>% 
  mutate(species_not_in_clem = str_replace(species_not_in_clem, "_", " ")) # 3117 names not in clements 2023

# Using the SAviTraits cross walk, update names trait_taxonomy_diff to the Clements taxonomy.

name_changes <- SAviTraits %>% 
  rownames_to_column() %>% 
  pivot_longer(-rowname) %>% 
  filter(any(trait_taxonomy_diff$species_not_in_clem %in% value), 
         .by = rowname) %>%
  pivot_wider(id_cols = rowname,
              names_from = name, 
              values_from = value) %>%
  select(-'rowname') %>% 
  arrange(eBird_Clements_v2022) 

# Extract names.

name_changes <- name_changes %>% 
  mutate(clem_v22_names = str_replace(eBird_Clements_v2022, " ", "_"))

clem_v22_names <- name_changes$clem_v22_names

names_to_fix <- setdiff(clem_v22_names,
                        clements_names) %>% 
  as.data.frame() %>% 
  rename(names_to_fix = '.') #190 names 

# Export
# write.csv(names_to_fix,
#           "trait_data/final_trait_dataframes/names_to_fix.csv",
#           row.names = FALSE) # these were manually updated.
# 
# write.csv(trait_taxonomy_final_na,
#           "trait_data/final_trait_dataframes/trait_taxonomy_final_na.csv",
#           row.names = FALSE)
# 
# write.csv(clements2023_names,
#           "trait_data/final_trait_dataframes/clements2023_names.csv",
#           row.names = FALSE)

# Creating final trait dataframe ------------------------------------------

# Load data with corrected names

names_to_fix_final <- read.csv("chapter_1/data/trait_data/final_trait_dataframes/names_to_fix_final.csv") %>% 
  filter(subspecies == 'FALSE') %>% 
  dplyr::mutate(new_name = str_replace(new_name, " ", "_")) # Note: these were manually updated.

names_to_fixII <- names_to_fix_final %>%
  dplyr::mutate(names_to_fix = str_replace(names_to_fix, "_", " ")) %>%
  dplyr::mutate(new_name = str_replace(new_name, "_", " ")) 


# Create final trait dataframe. This is the dataframe that will be used for all downstream analysis.

avonet <- AVONET2_eBird %>% 
  mutate(scientific_name = str_replace(scientific_name, " ", "_"))

clutch_size <- Amniote %>% 
  select('scientific_name',
         'litter_or_clutch_size_n') %>% 
  mutate(clutch_size = na_if(litter_or_clutch_size_n, -999)) %>% 
  select('scientific_name',
         'clutch_size')

gen_length <- bird_generation_length %>% 
  select('scientific_name',
         'gen_length')

# Dataframe with species old names.

species_traits_taxa <- old_names_all_df %>%
  as.data.frame() %>% 
  rename(scientific_name = '.') %>% 
  na.omit()

# List holding all the trait databases.

dataframes <- list(avonet,
                   elton,
                   NestTraits,
                   clutch_size,
                   gen_length)

# Join data together.

species_traits_na_df <- species_traits_taxa %>% 
  full_join(avonet, by = 'scientific_name')%>% 
  full_join(elton, by = 'scientific_name')%>% 
  full_join(NestTraits, by = 'scientific_name')%>% 
  full_join(clutch_size, by = 'scientific_name')%>% 
  full_join(gen_length, by = 'scientific_name') %>% 
  select(-c('diet_5cat',
            'diet_source',
            'diet_certainty',
            'diet_entered_by',
            'for_strat_source',
            'for_strat_spec_level',
            'for_strat_entered_by')) %>% 
  distinct() %>%
  dplyr::mutate(scientific_name = str_replace(scientific_name, "_", " "))

# First, update names to the Clements 2022 taxonomy using the SAVicross walk. Then update names to the Clements 2022 taxonomy u

final_name_correct <- SAviTraits %>% 
  rownames_to_column() %>% 
  pivot_longer(-rowname) %>% 
  filter(any(species_traits_na_df$scientific_name %in% value), .by = rowname) %>%
  pivot_wider(id_cols = rowname, names_from = name, values_from = value) %>%
  select(-'rowname') %>% 
  arrange(eBird_Clements_v2022) %>% 
  select('eBird_Clements_v2022')

# Names are now clem v22
final_species_traits_na_df <- final_name_correct %>% 
  left_join(species_traits_na_df, 
            by = c('eBird_Clements_v2022' = 'scientific_name')) 

# Names are now clem v23
final_species_traits_na_dfII <- final_species_traits_na_df %>% 
  left_join(names_to_fixII,
            by = c('eBird_Clements_v2022' = 'names_to_fix')) %>% 
  relocate(new_name, .after='eBird_Clements_v2022') %>% 
  mutate(new_name = coalesce(new_name,
                             eBird_Clements_v2022)) %>% 
  select(-c('eBird_Clements_v2022',
            'subspecies')) %>% 
  dplyr::mutate(new_name = str_replace(new_name, " ", "_")) %>% 
  rename(scientific_name = 'new_name') %>% 
  distinct(scientific_name, .keep_all = TRUE) 

# export data
write.csv(final_species_traits_na_dfII,"trait_data/final_trait_dataframes/functional_traits_na_final.csv",row.names = FALSE)


# misc --------------------------------------------------------------------
# 
# 
# names_to_fix_final <- read.csv("trait_data/final_trait_dataframes/names_to_fix_final.csv") %>% 
#   filter(subspecies == 'FALSE') %>% 
#   dplyr::mutate(new_name = str_replace(new_name, " ", "_"))
# 
# #creating final trait data frame
# avonet <- AVONET2_eBird %>% 
#   mutate(scientific_name = str_replace(scientific_name, " ", "_"))
# 
# clutch_size <- Amniote %>% 
#   select('scientific_name',
#          'litter_or_clutch_size_n') %>% 
#   mutate(clutch_size = na_if(litter_or_clutch_size_n, -999)) %>% 
#   select('scientific_name',
#          'clutch_size')
# 
# gen_length <- bird_generation_length %>% 
#   select('scientific_name',
#          'gen_length')
# 
# 
# species_traits_taxa <- old_names_all_df %>%
#   as.data.frame() %>% 
#   rename(scientific_name = '.') %>% 
#   na.omit()
# 
# dataframes <- list(avonet,
#                    elton,
#                    NestTraits,
#                    clutch_size,
#                    gen_length)
# 
# species_traits_na_df <- species_traits_taxa %>% 
#   full_join(avonet, by = 'scientific_name')%>% 
#   full_join(elton, by = 'scientific_name')%>% 
#   full_join(NestTraits, by = 'scientific_name')%>% 
#   full_join(clutch_size, by = 'scientific_name')%>% 
#   full_join(gen_length, by = 'scientific_name') %>% 
#   select(-c('diet_5cat',
#             'diet_source',
#             'diet_certainty',
#             'diet_entered_by',
#             'for_strat_source',
#             'for_strat_spec_level',
#             'for_strat_entered_by')) %>% 
#   distinct() %>%
#   dplyr::mutate(scientific_name = str_replace(scientific_name, "_", " "))
# 
# 
# #correcting names
# test <- SAviTraits %>% 
#   rownames_to_column() %>% 
#   pivot_longer(-rowname) %>% 
#   filter(any(species_traits_na_df$scientific_name %in% value), .by = rowname) %>%
#   pivot_wider(id_cols = rowname, names_from = name, values_from = value) %>%
#   select(-'rowname') %>% 
#   arrange(eBird_Clements_v2022) %>% 
#   select('eBird_Clements_v2022')
# 
# 
# names_to_fixII <- names_to_fix_final %>%
#   dplyr::mutate(names_to_fix = str_replace(names_to_fix, "_", " ")) %>%
#   dplyr::mutate(new_name = str_replace(new_name, "_", " "))
# 
# testII <- test %>% 
#   left_join(species_traits_na_df, 
#             by = c('eBird_Clements_v2022' = 'scientific_name')) 
# 
# 
# testIII <- testII %>% 
#   left_join(names_to_fixII,
#             by = c('eBird_Clements_v2022' = 'names_to_fix')) %>% 
#   relocate(new_name, .after='eBird_Clements_v2022') 
# 
# testIV <- testIII %>% 
#   mutate(new_name = coalesce(new_name,
#                              eBird_Clements_v2022)) %>% 
#   select(-c('eBird_Clements_v2022',
#             'subspecies')) %>% 
#   dplyr::mutate(new_name = str_replace(new_name, " ", "_")) %>% 
#   distinct()
# 
# 
# write.csv(testIV,"trait_data/final_trait_dataframes/functional_traits_na_final.csv",row.names = FALSE)
# 
# mutate(eBird_Clements_v2022 = replace_na(new_name, eBird_Clements_v2022))
# 
# mutate(eBird_Clements_v2022 = coalesce(testIII$eBird_Clements_v2022, 
#                                        testIII$new_name))
# 


