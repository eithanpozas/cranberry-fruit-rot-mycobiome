# R/07_pairwise_assoc_clr_spearman_stage_specific.R
source(here::here("R","00_setup.R"))

# ------------------------------------------------------------
# Ensure output folders exist (prevents "corrupted" 0-byte files)
# ------------------------------------------------------------
dir.create(here::here("outputs","figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("outputs","tables"),  recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Inputs
# ------------------------------------------------------------
phy_use <- readRDS(here::here("data","processed","phyloseq_full.rds"))

min_reads <- 500
prev_cut  <- 0.10
stages    <- c("asymptomatic", "rotten")

# ------------------------------------------------------------
# 1) Build Best_taxon phyloseq object
# ------------------------------------------------------------
make_phy_best <- function(phy){
  phy_tmp <- phy
  
  tax <- as.data.frame(phyloseq::tax_table(phy_tmp))
  
  # Build "Best_taxon" = deepest available label
  tax$Best_taxon <- dplyr::case_when(
    !is.na(tax$Genus)  & tax$Genus  != "" ~ paste0("g__", tax$Genus),
    !is.na(tax$Family) & tax$Family != "" ~ paste0("f__", tax$Family),
    !is.na(tax$Order)  & tax$Order  != "" ~ paste0("o__", tax$Order),
    !is.na(tax$Class)  & tax$Class  != "" ~ paste0("c__", tax$Class),
    !is.na(tax$Phylum) & tax$Phylum != "" ~ paste0("p__", tax$Phylum),
    TRUE                                 ~ "Unclassified_low_conf"
  )
  
  # write back taxonomy
  phyloseq::tax_table(phy_tmp) <- phyloseq::tax_table(as.matrix(tax))
  
  # agglomerate by Best_taxon
  phy_best <- phyloseq::tax_glom(phy_tmp, taxrank = "Best_taxon", NArm = FALSE)
  
  # make taxa names unique
  best_lab <- as.character(phyloseq::tax_table(phy_best)[, "Best_taxon"])
  phyloseq::taxa_names(phy_best) <- make.unique(best_lab, sep = "_dup")
  
  phy_best
}

# ------------------------------------------------------------
# 2) Pairwise associations function (stage-specific)
# ------------------------------------------------------------
pairwise_assoc_stage <- function(phy, stage, min_reads = 500, prev_cut = 0.10) {
  
  md <- as.data.frame(phyloseq::sample_data(phy))
  if (!("Treatment" %in% colnames(md))) {
    stop("Column 'Treatment' not found. Available columns: ",
         paste(colnames(md), collapse = ", "))
  }
  
  md$Treatment <- as.character(md$Treatment)
  keep_samples <- rownames(md)[md$Treatment == stage]
  if (length(keep_samples) < 3) stop("Too few samples for stage: ", stage)
  
  # subset samples
  phy_s <- phyloseq::prune_samples(keep_samples, phy)
  phy_s <- phyloseq::prune_taxa(phyloseq::taxa_sums(phy_s) > 0, phy_s)
  
  # depth filter
  if (!is.null(min_reads)) {
    phy_s <- phyloseq::prune_samples(phyloseq::sample_sums(phy_s) >= min_reads, phy_s)
    phy_s <- phyloseq::prune_taxa(phyloseq::taxa_sums(phy_s) > 0, phy_s)
  }
  
  # prevalence filter within stage
  otu <- as(phyloseq::otu_table(phy_s), "matrix")
  if (phyloseq::taxa_are_rows(phy_s)) otu <- t(otu)
  
  prev <- rowMeans(otu > 0)
  keep_taxa <- names(prev[prev >= prev_cut])
  
  phy_s <- phyloseq::prune_taxa(keep_taxa, phy_s)
  phy_s <- phyloseq::prune_taxa(phyloseq::taxa_sums(phy_s) > 0, phy_s)
  
  cat("\nStage:", stage,
      "\nSamples:", phyloseq::nsamples(phy_s),
      "\nTaxa:", phyloseq::ntaxa(phy_s), "\n")
  
  if (phyloseq::ntaxa(phy_s) < 3) {
    stop("Too few taxa after filtering for stage ", stage,
         ". Try lowering prev_cut or min_reads.")
  }
  
  # CLR transform
  # microbiome::transform("clr") uses a pseudo-count internally; still can yield non-finite
  phy_clr <- microbiome::transform(phy_s, "clr")
  
  mat <- as(phyloseq::otu_table(phy_clr), "matrix")
  if (phyloseq::taxa_are_rows(phy_clr)) mat <- t(mat)
  
  # Spearman across taxa (taxa as variables -> columns)
  rc <- Hmisc::rcorr(as.matrix(mat), type = "spearman")
  R <- rc$r
  P <- rc$P
  
  # Ensure proper dimnames (pheatmap likes these)
  if (is.null(rownames(R))) rownames(R) <- colnames(R)
  if (is.null(colnames(R))) colnames(R) <- rownames(R)
  
  # Unique pair mask
  ut <- upper.tri(P, diag = FALSE)
  
  # ---- BH-FDR matrix reconstruction ----
  padj <- matrix(NA_real_, nrow(P), ncol(P), dimnames = dimnames(P))
  padj_vec <- p.adjust(P[ut], method = "fdr")
  
  padj[ut] <- padj_vec
  padj[lower.tri(padj)] <- t(padj)[lower.tri(padj)]
  diag(padj) <- NA_real_
  
  # Build association table
  pairs <- which(ut, arr.ind = TRUE)
  
  assoc_tbl <- tibble::tibble(
    taxon1 = rownames(R)[pairs[,1]],
    taxon2 = colnames(R)[pairs[,2]],
    rho    = R[ut],
    p      = P[ut],
    padj   = padj_vec
  ) %>%
    dplyr::arrange(padj, dplyr::desc(abs(rho)))
  
  # sanity checks
  n_sig_pairs_mat <- sum(padj[ut] <= 0.05, na.rm = TRUE)
  n_sig_pairs_tbl <- sum(assoc_tbl$padj <= 0.05, na.rm = TRUE)
  stopifnot(n_sig_pairs_mat == n_sig_pairs_tbl)
  
  list(
    phy_stage = phy_s,
    R = R,
    P = P,
    padj = padj,
    table = assoc_tbl
  )
}

# ------------------------------------------------------------
# 3) Heatmap function with significance stars (robust file writing)
# ------------------------------------------------------------
plot_heatmap_with_sig <- function(Rmat, padjmat, title, breaks_vec, file = NULL) {
  
  Rmat <- as.matrix(Rmat)
  padjmat <- as.matrix(padjmat)
  
  # Make numeric-safe for clustering/plotting
  Rmat[!is.finite(Rmat)] <- NA_real_
  diag(Rmat) <- NA_real_
  
  # significance markers (avoid NA issues)
  stars <- matrix("", nrow = nrow(Rmat), ncol = ncol(Rmat), dimnames = dimnames(Rmat))
  stars[!is.na(padjmat) & padjmat <= 0.05] <- "*"
  diag(stars) <- ""
  
  # More reliable than manual png()+print()
  pheatmap::pheatmap(
    Rmat,
    breaks = breaks_vec,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    border_color = NA,
    display_numbers = stars,
    number_color = "black",
    fontsize_number = 10,
    main = title,
    filename = file
  )
}

# ------------------------------------------------------------
# 4) Run
# ------------------------------------------------------------
phy_best <- make_phy_best(phy_use)

res_list <- list()

for (st in stages) {
  
  res_list[[st]] <- pairwise_assoc_stage(
    phy_best, st,
    min_reads = min_reads,
    prev_cut = prev_cut
  )
  
  # write full table + significant subset
  readr::write_csv(
    res_list[[st]]$table,
    here::here("outputs","tables", paste0("pairwise_assoc_", st, "_all_pairs.csv"))
  )
  
  readr::write_csv(
    dplyr::filter(res_list[[st]]$table, padj <= 0.05),
    here::here("outputs","tables", paste0("pairwise_assoc_", st, "_sig_FDR05.csv"))
  )
}

# ------------------------------------------------------------
# 5) Heatmaps with shared scale
# ------------------------------------------------------------
res_asym <- res_list[["asymptomatic"]]
res_rot  <- res_list[["rotten"]]

# shared color scale (ignore diagonal NAs)
limA <- max(abs(res_asym$R), na.rm = TRUE)
limR <- max(abs(res_rot$R),  na.rm = TRUE)
lim  <- max(limA, limR)
bk   <- seq(-lim, lim, length.out = 101)

# Save per-stage heatmaps
plot_heatmap_with_sig(
  res_asym$R, res_asym$padj,
  title = "Asymptomatic (rho; * FDR <= 0.05)",  # ASCII only (prevents font/device issues)
  breaks_vec = bk,
  file = here::here("outputs","figures","Asymptomatic_pairwise_assoc.png")
)

plot_heatmap_with_sig(
  res_rot$R, res_rot$padj,
  title = "Rotten (rho; * FDR <= 0.05)",        # ASCII only
  breaks_vec = bk,
  file = here::here("outputs","figures","Rotten_pairwise_assoc.png")
)

message("Done. Tables in outputs/tables and heatmaps in outputs/figures.")