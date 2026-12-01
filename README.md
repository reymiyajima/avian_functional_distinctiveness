# Seasonality of Functional Distinctiveness in Global Avifauna

### Reymond J. Miyajima, Andre M. Bellve, Trevor S. Fristoe, James C. Mouton, and Marta A. Jarzyna

### [Preprint available here](https://static1.squarespace.com/static/64d11ef0e2d79f1d7c26a0e7/t/69d7a6627cf7c43db34892fd/1775740514230/Miyajima-etal_preprint2026.pdf)

### Data DOI: https://doi.org/10.6084/m9.figshare.31839307

### Please contact the first author for questions about the code or data: Reymond Miyajima (Rey.Miyajima@gmail.com)

-------------------------------------------------------------------------------

## Abstract: Functionally distinct species play outsized roles in ecological assemblages, as their unique characteristics often underpin key ecosystem functions. Although global patterns of functional distinctiveness have been documented, how these patterns vary seasonally remains unexplored, despite strong seasonal dynamics in many taxa. We present the first global assessment of seasonal variation in avian functional distinctiveness, examining local and global distinctiveness at both species and assemblage levels and contrasting migratory and resident species. At the assemblage-level, functional distinctiveness increases with distance from the equator, with the largest seasonal changes observed in boreal and Arctic regions. These patterns arise because migratory and resident birds contribute differently to functional diversity: migratory species are more functionally redundant than residents, leading to reduced assemblage distinctiveness upon migrants’ arrival. At the species-level, functional distinctiveness within local assemblages varies little between seasons and broadly correlates with species’ distinctiveness within the global avifauna. Our analysis also suggests that traits associated with pelagic specialization correlate most strongly with species’ global distinctiveness, while ground-foraging and nocturnality tend to underlie distinctiveness within local assemblages. Our results highlight the importance of migration in shaping spatial patterns of functional distinctiveness and reveal how migrants and residents contribute to assemblage functional diversity throughout the year.

-------------------------------------------------------------------------------

## Repository Directory

1. [Code]: Contains all code files used for the project
2. [Data]: Contains publicly available data files use for the project
3. [Supplemental]: Contains supplementary figures as .png files and tables as .csv files

-------------------------------------------------------------------------------

## R Code and Workflow

1. Data preparation:
   1. Link to code: R code to standardize taxonomies among trait data
   2. Link to code: R code to impute missing trait data.
   3. Link to Gower: R code to create global functional trait space.
   4. Link to seasonal raster code: R code to create June-August and December-February presence absence matrices at 110x110 km spatial resolution.
   5. Link to seasonal raster code:

2. Functional distinctiveness analysis:
   1. Link to code: R code to calculate species-level and assemblage-level functional distinctiveness.
   2. Link to code: R code to run null model simulations.
   3. Link to code: R code to group species into migrants, non-tropical residents, and tropical residents.
      
4. Statistical analysis:
   1. Link to code: R code to species-level analysis.
   2. Link to code: R code to species-level analysis.
   3. Link to code: R code to quality of functional space.
   4. Link to code: R code to assemblage-level analysis.
   5. Link to code: R code for supplemental maps.
   6. Link to code: R code for supplemental PCoA figure.


## Proprietary data
### Taxonomy data
1. : Clements 2023

### Functional trait and phylogenetic data
# Morphology
1. : Data from AVONET. Includes trait information (location, date, GPS coordinates, party hours [time spent surveying x number of people]) as well as butterflies observed (species name, species code, number observed). 
# Diet and foraging, nocturnality, and pelagic specialization
2. Eltontraits:
3. SAVitraits:
# Generation length
4. Bird:
# Phylogenetic data
5. Jetz 2012 phylo:

### Spatial data
1. Range maps from birdlife international: County-level data on proportion of open land, excluding water and urban land covers.

## Tables
.csv versions of the tables in the supplementary information. 
1. [S1_anova.csv](Tables/S1_Table_Richness.csv): 
2. [S2_trait_correlations.csv](Tables/S2_Table_Diversity.csv): 

## Data availability statement:

## Code availability statement: 
Code needed to run analyses (R scripts) is available at this GitHub repository: 
