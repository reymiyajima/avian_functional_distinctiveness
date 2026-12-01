# libraries ---------------------------------------------------------------
install.packages(c("dplyr", "gawdis", "tibble"),
                   repo =  "https://cran.case.edu/")

library(gawdis)
library(dplyr)
library(tibble)

# data --------------------------------------------------------------------

functional_traits <- read.csv('final_trait_dataframes/traits_impute_final_df.csv') %>% 
  column_to_rownames('X')

# gowers distance calculation ---------------------------------------------

# transforming body mass, generation length, and clutch size to log10 scale and making vertebrates one column
functional_traits_transformed <- functional_traits %>%
  select(-starts_with("phylo_")) %>% # remove phylo vectors
  mutate(mass = log10(mass),
         gen_length = log10(gen_length),
         clutch_size = log10(clutch_size)) %>% 
  rename(mass10 = mass,
         gen_length10 = gen_length,
         clutch_size10 = clutch_size,
         hand_wing_index10 = hand_wing_index) %>%
  mutate(diet_vert = diet_vend + diet_vect + diet_vfish + diet_vunk) %>%
  select(-c(
    "diet_vend",
    "diet_vect",
    "diet_vect",
    "diet_vfish",
    "diet_vunk")) %>% 
  relocate(diet_vert, 
           .after = diet_inv)

cat("Finished data prep...\n")

# designate trait groupings for the gower's distance (groups = different values)
trait_groups <- c(rep(1,4), #beak morphology trait group
                  2, # tarsus length
                  rep(3,4), # wing morphology trait group
                  4, # tail length
                  5, # body mass
                  rep(6, 7), #diet trait group
                  rep(7, 7), #foraging strata trait group
                  8, #pelagic specalist
                  9, #noctural species
                  10, #generation length
                  11) #clutch size
                
# check trait groups
# functional_traits_col <- colnames(functional_traits_transformed)
# cbind.data.frame(functional_traits_col, trait_groups)

# coding fuzzy traits: beak morphology,wing morphology, diet, and foraging stratum
fuzzy_groups <- c(1, 3, 6, 7)

functional_gower_dist_final <- gawdis(functional_traits_transformed,
                                      w.type = "optimize",
                                      groups = trait_groups,
                                      fuzzy = fuzzy_groups,
                                      opti.maxiter = 300)

saveRDS(functional_gower_dist_final,
        "./output_osc/functional_gower_dist_final.rds")