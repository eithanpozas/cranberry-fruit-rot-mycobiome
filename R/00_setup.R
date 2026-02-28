# R/00_setup.R
# Purpose: global setup for the cranberry CFR mycobiome analysis repo

suppressPackageStartupMessages({
  library(here)
  
  # project root
  library(here)
  
  # microbiome
  library(phyloseq)
  library(microbiome)
  library(vegan)
  library(ANCOMBC)
  
  # data wrangling
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  
  # plotting
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(gridExtra)
  library(scales)
  
  # mixed models + diagnostics
  library(lme4)
  library(lmerTest)
  library(DHARMa)
  
  # utilities
  library(Hmisc)
})

set.seed(42)

# ---- Paths----
paths <- list(
  data = list(
    asv_2023  = here("data", "processed", "ASV_2023.csv"),
    meta_2023 = here("data", "processed", "metadata_2023.csv"),
    asv_2024  = here("data", "processed", "ASV_2024.csv"),
    meta_2024 = here("data", "processed", "metadata_2024.csv")
  ),
  rds = list(
    phyloseq_full = here("data", "processed", "phyloseq_full.rds")
  ),
  out = list(
    figures = here("outputs", "figures"),
    tables  = here("outputs", "tables"),
    logs    = here("outputs", "logs")
  )
)

# Create output folders if needed
dir.create(paths$out$figures, recursive = TRUE, showWarnings = FALSE)
dir.create(paths$out$tables,  recursive = TRUE, showWarnings = FALSE)
dir.create(paths$out$logs,    recursive = TRUE, showWarnings = FALSE)

# Session info
writeLines(capture.output(sessionInfo()),
           con = file.path(paths$out$logs, "sessionInfo.txt"))