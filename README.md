# Seasonality of Functional Distinctiveness in Global Avifauna

### Reymond J. Miyajima, Andre M. Bellve, Trevor S. Fristoe, James C. Mouton, and Marta A. Jarzyna

### [Preprint available here](https://static1.squarespace.com/static/64d11ef0e2d79f1d7c26a0e7/t/69d7a6627cf7c43db34892fd/1775740514230/Miyajima-etal_preprint2026.pdf)

### Data DOI: https://doi.org/10.6084/m9.figshare.31839307

### Please contact the first author at (Rey.Miyajima@gmail.com) for questions about the code or data.

-------------------------------------------------------------------------------

### Abstract: Functionally distinct species play outsized roles in ecological assemblages, as their unique characteristics often underpin key ecosystem functions. Although global patterns of functional distinctiveness have been documented, how these patterns vary seasonally remains unexplored, despite strong seasonal dynamics in many taxa. We present the first global assessment of seasonal variation in avian functional distinctiveness, examining local and global distinctiveness at both species and assemblage levels and contrasting migratory and resident species. At the assemblage-level, functional distinctiveness increases with distance from the equator, with the largest seasonal changes observed in boreal and Arctic regions. These patterns arise because migratory and resident birds contribute differently to functional diversity: migratory species are more functionally redundant than residents, leading to reduced assemblage distinctiveness upon migrants’ arrival. At the species-level, functional distinctiveness within local assemblages varies little between seasons and broadly correlates with species’ distinctiveness within the global avifauna. Our analysis also suggests that traits associated with pelagic specialization correlate most strongly with species’ global distinctiveness, while ground-foraging and nocturnality tend to underlie distinctiveness within local assemblages. Our results highlight the importance of migration in shaping spatial patterns of functional distinctiveness and reveal how migrants and residents contribute to assemblage functional diversity throughout the year.

-------------------------------------------------------------------------------

## Repository Directory

1. [Code](code): Contains all code files used for the project.
2. [Data](https://doi.org/10.6084/m9.figshare.31839307): Contains publicly available data files use for the project.

-------------------------------------------------------------------------------

## R Code and Workflow

1. Data preparation:
   1. [Taxonomic harmonization](code/01_taxonomy_standardization.R): R code to standardize taxonomies among trait databases.
   2. [Seasonal presence absence matrices](code/02_presence_absence_matrices.R): R code to create June-August and December-February presence absence matrices at 110x110 km spatial resolution.
   3. [Raster name standardization](code/03_raster_prep_final.R): R code to update raster names to Clements 2023 taxonomy. 
   4. [Imputation](code/04_trait_data_impute.R): R code to impute missing trait data.
   5. [Corrected Gowers distance](code/05_gowers_distance.R): R code to create global functional trait space.

2. Functional distinctiveness analysis:
   1. [Functional distinctiveness](code/06_functional_distinctiveness_calculations.R): R code to calculate species-level and assemblage-level functional distinctiveness.
   2. [Null models](code/07_null_models.R): R code to run null model simulations.
   3. [Species' centroid](code/08_species_lat_script.R): R code to group species into migrants, non-tropical residents, and tropical residents.
      
4. Statistical analysis:
   1. [Regression and ANOVA](code/09_regression_analysis.R): R code to regression and ANOVA analyses.
   2. [Spatial autoregressive models](code/10_sar_models.R): R code for spatial autoregressive models.
   3. [Phylogeny](code/11_phylogeny.R): R code to phylogenetic signal calculation and phylogeny plot.
   4. [Trait space](code/12_trait_space.R): R code to quality of functional space analysis.
  
5. Figures:
   1. [Maps](code/13_maps.R): R code for statical moments maps.
   

## Links to open-source proprietary data.
### Taxonomic data
1. [Clements 2023](https://www.birds.cornell.edu/clementschecklist/introduction/updateindex/october-2023/): This is the year and authority used throughout the study,

### Functional trait and phylogenetic data
### Morphology
1. [AVONET](https://figshare.com/s/b990722d72a26b5bfead). This Included 11 continuous morphological traits
### Diet and foraging
2. [EltonTraits](https://doi.org/10.6084/m9.figshare.c.3306933): This Included proportional diet and foraging stratum traits as well as binary traits about which species are nocturnal and pelagic specialist.
3. [SAVitraits](https://zenodo.org/records/8006811): This Included temporally varying proportional diet information and was used in the imputation procedure.
### Generation length
4. [Generation length](https://conbio.onlinelibrary.wiley.com/doi/abs/10.1111/cobi.13486): This was a single continuous trait defined as the "average age of parents in a breeding population." Generation lengths were modeled values of age at first breeding, maximum longevity, and annual adult survival. See link for details.
### Clutch size
5. [Amniote](https://doi.org/10.6084/m9.figshare.c.3308127): This was a single continuous trait defined as the number of eggs per clutch.
### Phylogenetic data
6. [Phylogenies](https://birdtree.org/): A global phylogeny with evolutionary relationships for birds of the world. This was used in the imputation procedure.

### Spatial data
1. [Range maps](https://datazone.birdlife.org/dataset-information): From birdlife international. We retained the following range polygon attributes: resident (species known or thought very likely to be resident throughout the year), breeding (species known or thought very likely to occur regularly during the breeding season), and non-breeding (species known or thought very likely to occur regularly during the non-breeding season).
