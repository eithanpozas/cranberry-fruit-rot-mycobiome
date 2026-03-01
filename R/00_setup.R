# R/00_setup.R
# Purpose: global setup for the cranberry CFR mycobiome analysis repo

# -----------------------------
# 1) Install missing packages
# -----------------------------

cran_pkgs <- c(
  "here", "dplyr", "tidyr", "tibble", "stringr", "readr",
  "ggplot2", "patchwork", "pheatmap", "gridExtra", "scales",
  "lme4", "lmerTest", "DHARMa", "Hmisc", "vegan", "broom.mixed"
)

bioc_pkgs <- c(
  "phyloseq", "microbiome", "ANCOMBC"
)

installed <- rownames(installed.packages())

# Install CRAN packages
for (pkg in cran_pkgs) {
  if (!pkg %in% installed) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# Install BiocManager if needed
if (!"BiocManager" %in% installed) {
  install.packages("BiocManager")
}

# Install Bioconductor packages
for (pkg in bioc_pkgs) {
  if (!pkg %in% installed) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# -----------------------------
# 2) Load libraries
# -----------------------------
suppressPackageStartupMessages({
  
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
  library(broom.mixed)
  
  # utilities
  library(Hmisc)
})

set.seed(42)

# -----------------------------
# 3) Paths
# -----------------------------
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

# -----------------------------
# 4) Create output folders
# -----------------------------
dir.create(paths$out$figures, recursive = TRUE, showWarnings = FALSE)
dir.create(paths$out$tables,  recursive = TRUE, showWarnings = FALSE)
dir.create(paths$out$logs,    recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 5) Record session info
# -----------------------------
writeLines(
  capture.output(sessionInfo()),
  con = file.path(paths$out$logs, "sessionInfo.txt")
)