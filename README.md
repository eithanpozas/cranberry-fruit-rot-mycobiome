# cranberry-fruit-rot-mycobiome
## Description
This repository contains the code used to analyse the fungal community associated with cranberry fruit rot across phenological stages.  
The workflow imports ASV count tables and sample metadata, performs quality control and dataset harmonization, and conducts diversity, differential abundance, and taxon–taxon association analyses.
All analyses are implemented in R using a modular pipeline

---

## Data

The analysis requires:

- ASV count tables collapsed by taxonomy
- Sample metadata

These files are located in:

data/processed/

Raw sequencing reads are available in...

---

## Reproducibility

All scripts are self-contained and do not rely on objects in the global environment.  
Intermediate phyloseq objects are stored as `.rds` files to avoid recomputation.

To reproduce the full analysis, run the scripts in the following order from the project root:

## Software environment

Analyses were performed in R (version ≥ 4.2).  
Required packages are loaded in:

source("R/00_setup.R")

1. source("R/01_import_merge_phyloseq.R")  
   Imports count tables and metadata and generates the merged phyloseq object after quality control.

2. source("R/02_qc_and_finalize_phyloseq.R")  

   Applies final sample filtering, standardizes metadata, and creates the canonical analysis object:  
   data/processed/phyloseq_full.rds

4. source("R/03_alpha_diversity.R")  
   Calculates alpha diversity metrics and produces the corresponding figures and tables.

5. source("R/04_beta_diversity_permanova.R")  
   Computes Bray–Curtis dissimilarities (Hellinger-transformed), generates PCoA ordinations, and performs PERMANOVA and dispersion tests.

6. source("R/05_cfr_genera_prevalence.R")  
   Quantifies and visualizes the prevalence of cranberry fruit rot–associated genera across phenological stages.

7. source("R/06_ancombc_asymptomatic_vs_rotten.R")   
   Identifies differentially abundant taxa between asymptomatic and rotten fruit using ANCOM-BC2.

8. source("R/07_pairwise_assoc_clr_spearman_stage_specific.R")   
   Infers stage-specific taxon–taxon associations using CLR transformation, Spearman correlation, and BH–FDR correction.

All figures are written to:

outputs/figures/

All result tables are written to:

outputs/tables/


---

## Author

Eithan Pozas Rodríguez  
Department of Plant Pathology  
University of Wisconsin–Madison

---

## Citation

If you use this repository, please cite:

Pozas-Rodriguez et al., 2026. Host phenology drives directional assembly of the fruit endophytic mycobiome and precedes disease-associated community dominance in cranberry. Environmental Microbiome. https://doi.org/10.1186/s40793-026-00942-3
