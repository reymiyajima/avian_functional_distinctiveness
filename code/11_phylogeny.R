
# code for phylogenetic tree plot and calculating bloombergs k 

# libraries ---------------------------------------------------------------

# data manipulation and cleaning
library(tidyverse)
library(stringr)
library(forcats)
library(ape)
library(phytools)
library(magrittr)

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

# species functional distinctiveness values 
global_distinct <- read.csv("./chapter_1/data/functional_distinctiveness_values/new_global_distinctiveness_values.csv")

# jun-aug
ave_sp_ja <- readRDS("./chapter_1/data/functional_distinctiveness_values/ja_sitexspp_fd_vals.rds") %>% 
  apply(2,mean,na.rm = TRUE) 

# dec-feb
ave_sp_df <- readRDS("./chapter_1/data/functional_distinctiveness_values/df_sitexspp_fd_vals.rds") %>% 
  apply(2,mean,na.rm = TRUE) 

# migrant id
migrant_id <- read.csv("./chapter_1/data/migrant_id/migrant_id_final.csv")

# trait data
traits <- read.csv('./chapter_1/data/trait_data/final_trait_dataframes/trait_data_final.csv')

# tree
trees_final <- readRDS(file= "./chapter_1/data/phylogenetic_data/phylo_trees_final.rds")

# species centroids
sp_cent_df <- readRDS('./chapter_1/data/sp_cent_df.rds')

# data prep ---------------------------------------------------------------

# subset trait dataframe to include species used in this study 
traits_filtered <- traits %>% 
  dplyr::filter(scientific_name %in% global_distinct$species)  %>%
  # remove phylo vectors
  select(-starts_with("phylo_")) %>%  
  # log transform variables
  mutate(mass = log10(mass),
         gen_length = log10(gen_length),
         clutch_size = log10(clutch_size)) %>% 
  rename(mass10 = mass,
         gen_length10 = gen_length,
         clutch_size10 = clutch_size) %>%
  # make vert one column
  mutate(diet_vert = diet_vend + diet_vect + diet_vfish + diet_vunk) %>%
  select(-c(
    "diet_vend",
    "diet_vect",
    "diet_vect",
    "diet_vfish",
    "diet_vunk")) %>% 
  relocate(diet_vert, 
           .after = diet_inv)

# combine species-level values into a single dataframe
sp_lvl_values <- cbind(ave_sp_ja,
                       ave_sp_df, 
                       global_distinct$global_distinctiveness) %>% 
  as.data.frame() %>% 
  rownames_to_column("species") %>% 
  dplyr::left_join(sp_cent_df,
                   by = "species") %>% 
  mutate(
    abs_lat_cent = abs(ja_lat),
    migrant = case_when(
      species %in% migrant_id$species ~ "Migrant",
      abs_lat_cent >= 30  ~ "Non-tropical resident",
      abs_lat_cent >= -30 & abs_lat_cent < 30  ~ "Tropical resident" ),
    local_di = rowMeans(select(., ave_sp_ja,
                                    ave_sp_df), na.rm = TRUE)) %>%
  mutate(migrant = as.factor(migrant)) %>%
  rename(global_distinctiveness = V3) 


# filter these names out in the phylo
name_drop <- setdiff(trees_final[[1]]$tip.label,
                     traits_filtered$scientific_name)

# prune trees
pruned_tree_ls <- list()
for (i in 1:length(trees_final)) {
  
  pruned_tree_ls[[i]] <- drop.tip(trees_final[[i]],
                                  name_drop) }


# pick a tree
random_tree <- sample(sample(sample(pruned_tree_ls,100),7),1)


# filter species values for plotting
sp_lvl_values <- sp_lvl_values %>% 
  dplyr::filter(species %in% traits_filtered$scientific_name) %>% 
  dplyr::mutate(orders = traits_filtered$order,
                family = traits_filtered$family,
                local_diff = ave_sp_ja - ave_sp_df,
                delta_gs = global_distinctiveness - ave_sp_ja,
                delta_gw = global_distinctiveness - ave_sp_df,
                delta_ave = global_distinctiveness - local_di,
                abs_diff = abs(delta_ave),
                abs_local_diff = abs(local_diff),
                # these species have an NA family value
                # Suthora_davidiana  Paradoxornithidae
                # Plesiodryas_albonotata Petroicidae
                # Eopsaltria_placens 	Petroicidae
                family = ifelse(species == "Suthora_davidiana", "Paradoxornithidae", family),
                family = ifelse(species == "Plesiodryas_albonotata", "Petroicidae", family),
                family = ifelse(species == "Eopsaltria_placens", "Petroicidae", family))


# orders and families with highest difference -----------------------------

# in this section, non-passerine orders and passerine families with the largest difference between global and local distinct values and jun-aug and dec-feb values are identified

# identify top 10 orders with highest global-local differences
sp_lvl_values$orders <- as.factor(sp_lvl_values$orders)

# create data frame to inspect values
top_orders <- sp_lvl_values %>%
  group_by(orders) %>%
  summarize(
    global_order = mean(global_distinctiveness),
    local_order = mean(local_di),
    diff_order = abs(global_order - local_order)) %>%
  mutate(top_type = if_else(global_order > local_order, "global", "local"),
         global = "Global difference")

# globally, are more orders distinct globally or locally?
nrow(top_orders %>% 
  dplyr::filter(top_type == "global"))  > nrow(top_orders %>% 
  dplyr::filter(top_type == "local"))

# there are more locally distinct orders

# orders with the highest difference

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

# identify top 10 orders with highest seasonal differences

# create data frame to inspect values
top_season <- sp_lvl_values %>%
  group_by(orders) %>%
  summarize(
    sum_value = mean(ave_sp_ja),
    wint_value = mean(ave_sp_df),
    diff_season = abs(sum_value - wint_value)) %>%
  mutate(top_type = if_else(sum_value > wint_value, "summer", "winter"),
         global = "Global difference")

# orders with the highest difference

# are more orders distinct in summer or winter?
nrow(top_season %>% 
       dplyr::filter(top_type == "summer"))  > nrow(top_season %>% 
                                                      dplyr::filter(top_type == "winter"))

# there are more locally distinct order in the summer


# orders where jun-aug distinct > dec-feb distinct

distinct_sum <- c("Phaethontiformes", # Tropic bird
                  "Apterygiformes", # Kiwi
                  "Gaviiformes", # Loons
                  "Charadriiformes", # Shorebirds
                  "Coraciiformes"# Kingfishers
)

# orders where jun-aug distinct < dec-feb distinct

distinct_wint <- c("Sphenisciformes", # Penguins
                   "Procellariiformes", # seabirds
                   "Anseriformes", # Waterfowl
                   "Columbiformes", # Pigeons
                   "Leptosomiformes" # Cuckoo-roller
)


# repeat procedure for passerine families 


# identify top 10 families with highest global-local differences
sp_lvl_values$family <- as.factor(sp_lvl_values$family)

# create data frame to inspect values
top_pass <- sp_lvl_values %>%
  filter(orders == "Passeriformes") %>%
  group_by(family) %>%
  summarize(global_fam = mean(global_distinctiveness),
            local_fam = mean(local_di),
            diff_fam = abs(global_fam - local_fam)) %>%
  mutate(top_type = if_else(global_fam > local_fam, "global", "local"),
         global = "Global difference")


# globally, are more families distinct globally or locally?
nrow(top_pass %>% 
       dplyr::filter(top_type == "global"))  > nrow(top_pass %>% 
                                                      dplyr::filter(top_type == "local"))

# there are more locally distinct orders


# top passerine families with highest global-local difference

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

# identify top 10 families with highest seasonal differences

# create data frame to inspect values
pass_season <- sp_lvl_values %>%
  filter(orders == "Passeriformes") %>%
  group_by(family) %>%
  summarize(sum_value = mean(ave_sp_ja),
            wint_value = mean(ave_sp_df),
            diff_season = abs(sum_value - wint_value)) %>%
  mutate(top_type = if_else(sum_value > wint_value, "summer", "winter"))


# are more orders distinct in summer or winter?
nrow(pass_season %>% 
       dplyr::filter(top_type == "summer"))  > nrow(pass_season %>% 
                                                      dplyr::filter(top_type == "winter"))

# there are more locally distinct order in the summer

# top passerine families with highest seasonal differences

# families where jun-aug distinct > dec-feb distinct
distinct_sum_pass <- c(
  "Teretistridae", # Cuban warblers
  "Icteriidae", # chats, boblink
  "Calcariidae" # longspurs and snow buntings
  )

# families where jun-aug distinct < dec-feb distinct
distinct_wint_pass <- c(                       
  "Bombycillidae", # waxwings
  "Aegithalidae", # bushtits
  "Cinclidae", # dippers
  "Regulidae", # kinglet
  "Tichodromidae", # wallcreeper
  "Certhiidae", # treecreepers
  "Paridae" # tits
  )

# add columns to sp_lvl_values identify the orders and families with the highest differences
sp_lvl_values_df <- sp_lvl_values %>%
  mutate(top_orders = case_when(
    # add "local" to signal if the order is more local distinct and vice versa
    orders %in% top_local ~ "Local",
    orders %in% top_global ~ "Global",
    TRUE ~ NA),
    top_season_ord = case_when(
      # add "Summer" to signal if the order is more local distinct during jun-aig and vice versa
      orders %in% distinct_sum ~ "Summer",   
      orders %in% distinct_wint ~ "Winter",
      TRUE ~ NA),
    top_pass = case_when(
      family %in% top_local_pass ~ "Local",
      family %in% top_global_pass ~ "Global",
      TRUE ~ NA),
    top_season_pass = case_when(
      family %in% distinct_sum_pass ~ "Summer",
      family %in% distinct_wint_pass ~ "Winter",
      TRUE ~ NA),
    top_birds = coalesce(top_orders,
                         top_pass),
    top_season = coalesce(top_season_ord,
                          top_season_pass))

# identify proportions of migrants in orders and families

# orders
top_orders <- sort(unique(c(top_global,
                            top_local,
                            distinct_sum,
                            distinct_wint)))

# loop for calculating proportion of orders
for (i in 1:length(top_orders)) {
  
  # pull out bird orders one by one
  bird_order <- top_orders[[i]]
  
  # get migrant column for specific order
  prop_mig <- sp_lvl_values_df %>% 
    dplyr::filter(orders == bird_order) %>% 
    dplyr::select(migrant) 
  
  # calculate proportion of migrants for top order
  print(proportions(table(prop_mig)))
  
}


# families
top_fams <- sort(unique(c(top_global_pass,
                          top_local_pass,
                          distinct_sum_pass,
                          distinct_wint_pass)))

# loop for calculating proportion of orders
for (j in 1:length(top_fams)) {
  
  # pull out bird orders one by one
  bird_fams <- top_fams[[j]]
  
  # get migrant column for specific order
  prop_mig <- sp_lvl_values_df %>% 
    dplyr::filter(family == bird_fams) %>% 
    dplyr::select(migrant) 
  
  # calculate proportion of migrants for top order
  print(proportions(table(prop_mig)))
  
}

# include distinctiveness values to the phylogeny for plotting
tree <- random_tree[[1]] %>% 
  full_join(sp_lvl_values_df,
            by = c("label" = "species"))

# phylogenetic tree plot --------------------------------------------------

(tree_diff <- ggtree(tree,
                     layout="fan",
                     # open.angle = 180,
                     size = 0.05,
                     aes(color = migrant)) +
   scale_color_manual(values = c("#fed766",
                                 "#fe4a49",
                                 "#009fb7")) +
   new_scale_fill() +
   geom_fruit(geom=geom_col,
              mapping=aes(x = local_diff,
                          fill = top_season),
              alpha = 1,
              width = 4,
              pwidth = .25,
              offset = .3)  +
   scale_fill_manual(
     values = c("#f28e2b",
                "#1f4e79"),
     na.value = "#a9a5a1")  +
   new_scale_fill() +
   geom_fruit(geom=geom_col,
              mapping=aes(x = delta_ave,
                          fill = top_birds),
              alpha = 1,
              width = 4,
              pwidth = .5,
              offset = .35) +
   scale_fill_manual(
     values = c(
       "#6e57fa",
       "#5cb85c"),
     na.value = "#a9a5a1") +
   theme_tree(plot.margin=unit(c(-0.10,-0.10,-0.10,-0.10),
                               "null")) +
   theme(legend.position = "none"))

# save plot
ggsave(plot = tree_diff,
       "./chapter_1/figures/phyloII.pdf",
       width = 90,
       height = 90,
       units = "mm", 
       dpi = 600)


# box  plots --------------------------------------------------------------


# global-local difference for orders --------------------------------------

# plot all orders but highlight the orders with highest absolute difference between global-local fdist 

# make a vector with global and local birds with highest absolute difference

top_gl_lc_adiff <- c(top_global,
                     top_local)

# change orders to common name
# test <- sp_lvl_values %>%
#   dplyr::filter(orders %in% top_gl_lc_adiff) %>% 
#   dplyr::mutate(order = recode(
#     "Procellariiformes" =
#   ))



# bottom box plots

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct

(global_box_order <- ggplot(sp_lvl_values_df %>%
                            dplyr::filter(orders %in% top_gl_lc_adiff),
                            aes(x= abs_diff,
                                y=fct_rev(orders),
                                fill=top_orders)) +
    geom_boxplot(width = .3,
                 size = .3) +
    scale_y_discrete(labels = c(
      "Apterygiformes" = "Kiwi (0 | n = 5)",
      "Cathartiformes" = "New world vulture (0.14 | n = 7)",
      "Eurypygiformes"  = "Kagu and Sunbittern (0 | n = 2)",
      "Gaviiformes" = "Loons (1 | n = 5)",
      "Mesitornithiformes" = "Mesite  (0 | n = 3)",
      "Phaethontiformes" = "Tropicbirds (1 | n = 3)",
      "Procellariiformes" = "Seabirds (0.98 | n = 132)",
      "Rheiformes" = "Rhea (0 | n = 2)",
      "Sphenisciformes" = "Penguins (0.88 | n = 18)",
      "Strigiformes" = "Owls (0.06 | n = 208)"
      
    )) +
    scale_fill_manual(
      values = c("#6e57fa",
                 "#5cb85c")) + 
    geom_boxplot(
      data = top_orders,
        aes(x=diff_order, 
            y= global),
            inherit.aes = FALSE,
      fill = "#5cb85c",
      alpha = .5,
      width = .3,
      size = .3) + 
    # geom_point(aes(x=abs_diff, 
    #                y= Global),
    #            inherit.aes = FALSE,size = 2) +
    theme_bw() +
    labs(x = "",
         y = "") +
    ggtitle("Non-passerine orders") +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 7),
          axis.text.x = element_text(size = 7),
          axis.title.y = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          title = element_text(size = 7)))

# save output
# ggsave(plot = global_box_order,
#        "./chapter_1/figures/global_box_order.png",
#        width = 12,
#        height = 12,
#        units = 'in')


# seasonal difference for orders ------------------------------------------

# plot all orders but highlight the orders with highest absolute difference between global-local fdist 

top_ssn_adiff <- c(distinct_sum,
                   distinct_wint)

# bottom box plots

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct

(ssn_box_order <- ggplot(sp_lvl_values_df %>%
                              dplyr::filter(orders %in% top_ssn_adiff) %>% 
                              dplyr::mutate(Global = "Global difference"),
                            aes(x= abs_local_diff,
                                y=fct_rev(orders),
                                fill=top_season)) +
    geom_boxplot(width = .3,
                 size = .3) +
    scale_y_discrete(labels = c(
      "Anseriformes" = "Waterfowl (0.54 | n = 169)",
      "Apterygiformes" = "Kiwi (0 | n = 5)",
      "Charadriiformes"  = "Shorebirds (0.7 | n = 375)",
      "Columbiformes" = "Doves (0.07 | n = 324)",
      "Coraciiformes" = "Kingfishers (0.15 | n = 171)",
      "Gaviiformes" = "Loons (1 | n = 5)",
      "Leptosomiformes" = "Cuckoo-roller (0 | n = 1)",
      "Phaethontiformes" = "Tropicbirds (1 | n = 3)",
      "Procellariiformes" = "Seabirds (0.98 | n = 132)",
      "Sphenisciformes" = "Penguins (0.88 | n = 18)"
    )) +
    scale_fill_manual(
      values = c("#f28e2b",
                 "#1f4e79")) + 
    geom_boxplot(
      data = top_season %>% 
        dplyr::mutate(Global = "Global difference"),
      aes(x=diff_season,
          y= Global),
      inherit.aes = FALSE,
     fill = "#f28e2b",
     alpha = .5,
     width = .3,
     size = .3) + 
    # geom_point(aes(x=abs_diff, 
    #                y= Global),
    #            inherit.aes = FALSE,size = 2) +
    theme_bw() +
    labs(x = "",
         y = "") +
    ggtitle("Non-passerine orders") +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 7),
          axis.text.x = element_text(size = 7),
          axis.title.y = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          title = element_text(size = 7)))

# save output
# ggsave(plot = global_box_order,
#        "./chapter_1/figures/global_box_order.png", 
#        width = 12,
#        height = 12,
#        units = 'in')

# global-local difference for families ------------------------------------

# plot all orders but highlight the passerine families with highest absolute difference between global-local fdist 

# make a vector with global and local families with highest absolute difference

top_pass_adiff <- c(top_global_pass,
                     top_local_pass)

# bottom box plots

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct

(global_box_pass <- ggplot(sp_lvl_values_df %>%
                              dplyr::filter(family %in% top_pass_adiff),
                            aes(x= abs_diff,
                                y=fct_rev(family),
                                fill=top_pass)) +
    geom_boxplot(width = .3,
                 size = .3) +
    scale_y_discrete(labels = c(
      "Acanthisittidae" = "New Zealand wrens (0 | n = 169)",
      "Acrocephalidae" = "Reed warblers (0.43 | n = 5)",
      "Callaeidae"  = "New Zealand wattlebirds (0 | n = 4)",
      "Corcoracidae" = "Australian mudnesters (0 | n = 2)",
      "Estrildidae" = "Waxbills (0 | n = 137)",
      "Mohouidae" = "New Zealand creepers (0 | n = 3)",
      "Neosittidae" = "Sittellas  (0 | n = 3)",
      "Notiomystidae" = "Stitchbird (0 | n = 1)",
      "Rhagologidae" = "Mottled berryhunter (0 | n = 1)",
      "Viduidae" = "Indigos (0 | n = 20)"
    )) +    scale_fill_manual(
      values = c("#6e57fa",
                 "#5cb85c")) + 
    geom_boxplot(
      data = top_pass %>% 
        dplyr::mutate(Global = "Global difference"),
      aes(x = diff_fam,
          y= Global),
          inherit.aes = FALSE,
          fill = "#5cb85c",
      alpha = .5,
      width = .5,
      size = .5) + 
    # geom_point(aes(x=abs_diff, 
    #                y= Global),
    #            inherit.aes = FALSE,size = 2) +
    theme_bw() +
    labs(x = "Absolute global-local difference",
         y = "") +
    ggtitle("Passerine families") +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 7),
          axis.text.x = element_text(size = 7),
          axis.title.y = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          title = element_text(size = 7)))

# save output
# ggsave(plot = global_box_order,
#        "./chapter_1/figures/global_box_order.png", 
#        width = 12,
#        height = 12,
#        units = 'in')

# seasonal difference for families ----------------------------------------

# plot all orders but highlight the families with highest absolute difference between global-local fdist 

top_ssn_adiff_pass <- c(distinct_sum_pass,
                        distinct_wint_pass)

# bottom box plots

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct

(ssn_box_pass <- ggplot(sp_lvl_values_df %>%
                           dplyr::filter(family %in% top_ssn_adiff_pass),
                         aes(x= abs_local_diff,
                             y=fct_rev(family),
                             fill=top_season_pass)) +
    geom_boxplot(width = .3,
                 size = .3) +
    scale_y_discrete(labels = c(
      "Aegithalidae" = "Long-tailed tits (0.2 | n = 10)",
      "Bombycillidae" = "Waxwings (1 | n = 3)",
      "Calcariidae"  = "Longspurs (1 | n = 6)",
      "Certhiidae" = "Treecreepers (0.36 | n = 11)",
      "Cinclidae" = "Dippers (0.2| n = 5)",
      "Icteriidae" = "Yellow-breasted chat (1 | n = 1)",
      "Paridae" = "Chickadees  (0.06 | n = 60)",
      "Regulidae" = "kinglets  (0 | n = 6)",
      "Teretistridae" = "Cuban warblers (0 | n = 2)",
      "Tichodromidae" = "Wallcreeper (1| n = 1)"
    )) +
    scale_fill_manual(
      values = c("#f28e2b",
                 "#1f4e79")) + 
    geom_boxplot(
      data = pass_season %>% 
        dplyr::mutate(Global = "Global difference"),
      aes(x=diff_season,
          y= Global),
          inherit.aes = FALSE,
          fill = "#f28e2b",
      alpha = .5,
      width = .3,
      size = .3) + 
    # geom_point(aes(x=abs_diff, 
    #                y= Global),
    #            inherit.aes = FALSE,size = 2) +
    theme_bw() +
    labs(x = "Absolute seasonal difference",
         y = "") +
    ggtitle("Passerine families") +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 7),
          axis.text.x = element_text(size = 7),
          axis.title.y = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          title = element_text(size = 7)))

# save output
# ggsave(plot = global_box_order,
#        "./chapter_1/figures/global_box_order.png", 
#        width = 12,
#        height = 12,
#        units = 'in')


# plot box plots together -------------------------------------------------

(box_plots <- ssn_box_order +
   ssn_box_pass +
     plot_layout(
     ncol = 1,
     nrow = 2,
     widths = c(1, # width of first column
                1), # width of second column
     heights = c(1, # height of first row
                 1 # height of second row
                 ))) 

ggsave(plot = box_plots,
       "./chapter_1/figures/box_plots.svg",
       width = 90,
       height = 120,
       units = 'mm',
       dpi = 300)

(box_plots_pass <- global_box_order +
    global_box_pass +
    plot_layout(
      ncol = 1,
      nrow = 2,
      widths = c(1, # width of first column
                 1), # width of second column
      heights = c(1, # height of first row
                  1 # height of second row
      ))) 

ggsave(plot = box_plots_pass,
       "./chapter_1/figures/box_plots_pass.svg",
       width = 90,
       height = 120,
       units = 'mm')


# fdist phylogenetic signal -----------------------------------------------

# test whether global and local fdist has a phylogenetic signal

# filter these names out in the phylo
name_drop <- setdiff(trees_final[[1]]$tip.label,
                     global_distinct$species)

# prune trees
pruned_tree_ls <- list()
for (i in 1:length(trees_final)) {
  
  pruned_tree_ls[[i]] <- drop.tip(trees_final[[i]],
                                  name_drop) }

# select 100 random trees
random_trees <- sample(pruned_tree_ls,100) 

# create list to store results in
global_sig <- list()

# loop through trees and calculate bloomberg's k
tic()
for (i in 1:length(random_trees)) {
  
  # calculate species global distinct phylo signal
  global_sig[[i]] <- phylosig(random_trees[[i]],
                              global_distinct$global_distinctiveness,
                              method = "K",
                              test = TRUE)
}
beep();toc() # takes like 3 days

# save output
# saveRDS(global_sig,
#         file = "./chapter_1/data/phylogenetic_data/global_sig.rds")

# read in values
global_sig <- readRDS("./chapter_1/data/phylogenetic_data/global_sig.rds")

# create list to store results in
global_ls <- list()
global_p <- list()
for (i in 1:100) {
  
  # for each tree, pull out the bloomberg's k value
  global_ls[[i]] <- global_sig[[i]][[1]]
  global_p[[i]] <- global_sig[[i]][[2]]
  
  # average all 100 k values. this accounts for phylogenetic uncertainty
  mean(unlist(global_ls))
  mean(unlist(global_p))
}

# local fdist

# create list to store results in
local_sig <- list()

# loop through trees and calculate bloomberg's k
tic()
for (i in 1:length(random_trees)) {
  
  # calculate species global distinct phylo signal
  local_sig[[i]] <- phylosig(random_trees[[i]],
                             global_distinct$global_distinctiveness,
                             method = "K",
                             test = TRUE)
}
beep();toc() #  takes like 3 days

# save output
# saveRDS(local_sig,
#         file = "./chapter_1/data/phylogenetic_data/local_sig.rds")

# read in values
local_sig <- readRDS("./chapter_1/data/phylogenetic_data/local_sig.rds")

# create list to store results in
local_ls <- list()
local_p <- list()
for (i in 1:100) {
  
  # for each tree, pull out the bloomberg's k value
  # local_ls[[i]] <- local_sig[[i]][[1]]
  local_p[[i]] <- local_sig[[i]][[2]]
  
  
  # average all 100 k values. this accounts for phylogenetic uncertainty
  mean(unlist(local_ls))
  mean(unlist(local_p))
}

# misc --------------------------------------------------------------------
# all orders boxplots -----------------------------------------------------

# plot all orders but highlight the orders with highest difference between global-local fdist 

# bottom box plots

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct
global_data <- sp_lvl_values_df %>%
  dplyr::mutate(top_gfist = orders %in% top_global)


(global_box_order <- ggplot(global_data, 
                            aes(x=global_distinctiveness, 
                                y=fct_rev((orders)),
                                fill=top_gfist)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#6e57fa")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Global FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 20)))

# save output
# ggsave(plot = global_box_order,
#        "./chapter_1/figures/global_box_order.png", 
#        width = 12,
#        height = 12,
#        units = 'in')

# repeat but for local fdist
local_data <- sp_lvl_values_df %>%
  dplyr::mutate(top_lfist = orders %in% top_local)


(local_box_order <- ggplot(local_data, 
                           aes(x=local_di, 
                               y=fct_rev((orders)),
                               fill=top_lfist)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#5cb85c")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Average local FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank()))

# save output
# ggsave(plot = local_box_order,
#        "./chapter_1/figures/local_box_order.png", 
#        width = 12,
#        height = 12,
#        units = 'in')

# plot together 
(fdist_order_plot <- (global_box_order+local_box_order))

# save output
ggsave(plot = fdist_order_plot,
       "./chapter_1/figures/fdist_order_plot.png", 
       width = 22,
       height = 20,
       units = 'in')

# seasonal split 

# jun-aug

# filter data to only include orders in top_season_order. these orders have a large seasonal difference but were more distinct during jun-aug
ja_data <- sp_lvl_values_df %>%
  dplyr::mutate(top_ja_ord = orders %in% distinct_sum)


(ja_box_order <- ggplot(ja_data, 
                        aes(x=ave_sp_ja, 
                            y=fct_rev((orders)),
                            fill=top_ja_ord)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#ed1c59")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Jun-Aug FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_text(size = 20),
          axis.text.y = element_text(size = 20)))


# filter data to only include orders in top_season_order. these orders have a large seasonal difference but were more distinct during dec-feb
df_data <- sp_lvl_values_df %>%
  dplyr::mutate(top_df_ord = orders %in% distinct_wint)


(df_box_order <- ggplot(df_data, 
                        aes(x=ave_sp_df, 
                            y=fct_rev((orders)),
                            fill=top_df_ord)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#3eccf9")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Dec-Feb FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank()))

# plot together 
(fdist_order_plot_season <- (ja_box_order+df_box_order))

# save output
# ggsave(plot = fdist_order_plot_season,
#        "./chapter_1/figures/fdist_order_plot_season.png", 
#        width = 22,
#        height = 20,
#        units = 'in')



# all passerine families boxplots -----------------------------------------

# plot all passerine families but highlight the families with highest difference between global-local fdist 

# filter data to only include orders in top_global. these orders have a large difference but were globally distinct
global_data_pass <- sp_lvl_values_df %>%
  dplyr::mutate(top_gfist_pass = family %in% top_global_pass) %>% 
  dplyr::filter(orders == "Passeriformes")

(global_box_pass <- ggplot(global_data_pass, 
                           aes(x=global_distinctiveness, 
                               y=fct_rev((family)),
                               fill=top_gfist_pass)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#6e57fa")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Global FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_text(size = 5),
          axis.text.y = element_text(size = 10)))


# local fdist

local_data_pass <- sp_lvl_values_df %>%
  dplyr::mutate(top_lfist = orders %in% top_local_pass) %>% 
  dplyr::filter(orders == "Passeriformes")


(local_box_pass <- ggplot(local_data_pass, 
                          aes(x=local_di, 
                              y=fct_rev((family)),
                              fill=top_lfist)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#5cb85c")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Average local FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank()))


# plot together

(fdist_pass_plot <- (global_box_pass+local_box_pass))

# save output
ggsave(plot = fdist_pass_plot,
       "./chapter_1/figures/fdist_pass_plot.png", 
       width = 22.5,
       height = 20,
       units = 'in')

# seasonal split 

# jun-aug 

# filter data to only include orders in top_season_order. these orders have a large seasonal difference but were more distinct during jun-aug
ja_data_pass <- sp_lvl_values_df %>%
  dplyr::mutate(top_ja_pass = family %in% distinct_sum_pass) %>% 
  dplyr::filter(orders == "Passeriformes")


(ja_box_pass <- ggplot(ja_data_pass, 
                       aes(x=ave_sp_ja, 
                           y=fct_rev((family)),
                           fill=top_ja_pass)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#ed1c59")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Jun-Aug FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_text(size = 10),
          axis.text.y = element_text(size = 10)))


# dec-feb 

# filter data to only include orders in top_season_order. these orders have a large seasonal difference but were more distinct during dec-feb
df_data_pass <- sp_lvl_values_df %>%
  dplyr::mutate(top_df_pass = family %in% distinct_wint_pass) %>% 
  dplyr::filter(orders == "Passeriformes")


(df_box_pass <- ggplot(df_data_pass, 
                       aes(x=ave_sp_df, 
                           y=fct_rev((family)),
                           fill=top_df_pass)) + 
    geom_boxplot(width = .75,
                 size = 1) + 
    scale_fill_manual(
      values = c("#dcdcdc",
                 "#3eccf9")) +
    # scale_x_continuous(limits = c(0.075, .30), 
    #                    breaks = seq(0.10, 0.30,
    #                                 by = 0.05)) +
    xlim(0.075,0.31) +
    labs(x = expression(paste("Dec-Feb FDist" [S])),
         y = " ") +
    theme_bw() +
    theme(legend.position = "none") +
    theme(axis.title.x = element_text(size = 25),
          axis.text.x = element_text(size = 25),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank()))

# plot together

(fdist_pass_plot_season <- (ja_box_pass+df_box_pass))

# save plot
# ggsave(plot = fdist_pass_plot_season,
#        "./chapter_1/figures/fdist_pass_plot_season.png", 
#        width = 22.5,
#        height = 20,
#        units = 'in')

