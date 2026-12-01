# Seasonality of Functional Distinctiveness in Global Avifauna

### Reymond J. Miyajima, Andre M. Bellve, Trevor S. Fristoe, James C. Mouton, and Marta A. Jarzyna

### [Preprint available here](https://static1.squarespace.com/static/64d11ef0e2d79f1d7c26a0e7/t/69d7a6627cf7c43db34892fd/1775740514230/Miyajima-etal_preprint2026.pdf)

### Data DOI: https://doi.org/10.6084/m9.figshare.31839307

### Please contact the first author for questions about the code or data: Reymond Miyajima (Rey.Miyajima@gmail.com)

-------------------------------------------------------------------------------

## Abstract: Functionally distinct species play outsized roles in ecological assemblages, as their unique characteristics often underpin key ecosystem functions. Although global patterns of functional distinctiveness have been documented, how these patterns vary seasonally remains unexplored, despite strong seasonal dynamics in many taxa. We present the first global assessment of seasonal variation in avian functional distinctiveness, examining local and global distinctiveness at both species and assemblage levels and contrasting migratory and resident species. At the assemblage-level, functional distinctiveness increases with distance from the equator, with the largest seasonal changes observed in boreal and Arctic regions. These patterns arise because migratory and resident birds contribute differently to functional diversity: migratory species are more functionally redundant than residents, leading to reduced assemblage distinctiveness upon migrants’ arrival. At the species-level, functional distinctiveness within local assemblages varies little between seasons and broadly correlates with species’ distinctiveness within the global avifauna. Our analysis also suggests that traits associated with pelagic specialization correlate most strongly with species’ global distinctiveness, while ground-foraging and nocturnality tend to underlie distinctiveness within local assemblages. Our results highlight the importance of migration in shaping spatial patterns of functional distinctiveness and reveal how migrants and residents contribute to assemblage functional diversity throughout the year.

-------------------------------------------------------------------------------

## Repository Directory

1. [code](code): Contains all code files used for the project.
2. [data](data): Contains publicly available data files use for the project.

-------------------------------------------------------------------------------

## R Code and Workflow

1. Data preparation:
   1. Taxonomic harmonization](): R code to standardize taxonomies among trait data
   2. Seasonal presence absence matrices](): R code to create June-August and December-February presence absence matrices at 110x110 km spatial resolution.
   3. Raster name standardization]():
   4. Imputation](): R code to impute missing trait data.
   5. Corrected Gowers distance](): R code to create global functional trait space.

2. Functional distinctiveness analysis:
   1. Functional distinctiveness](): R code to calculate species-level and assemblage-level functional distinctiveness.
   2. Null models](): R code to run null model simulations.
   3. Species' centroid](): R code to group species into migrants, non-tropical residents, and tropical residents.
      
4. Statistical analysis:
   1. Regression and ANOVA](): R code to regression and ANOVA analyses.
   2. spatial autoregressive models](): R code for spatial autoregressive models.
   3. Phylogeny](): R code to phylogenetic signal calculation and phylogeny plot.
   4. Trait space](): R code to quality of functional space analysis.
  
5. Figures:
   1. [Maps](): R code for statical moments maps.
   

## Links to open-source proprietary data.
### Taxonomic data
1. [Clements 2023](): This is the year and authority used throughout the study,

### Functional trait and phylogenetic data
# Morphology
1. [AVONET](). This Included morphological information such as: 
# Diet and foraging, nocturnality, and pelagic specialization
2. [EltonTraits](): This Included diet and foraging stratum as well as which species are nocturnal and pelagic specialist.
3. [SAVitraits](): This Included temporally varying diet information and was used in the imputation proceedure. d
# Generation length
4. [Generation length]():
# Clutch size
5. [Amniote]():
# Phylogenetic data
6. [Phylogenies]:

### Spatial data
1. Range maps](): from birdlife international.

## Code availability statement: 
Code needed to run analyses (R scripts) is available at this GitHub repository: 
