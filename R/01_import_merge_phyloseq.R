# R/01_import_merge_phyloseq.R
source(here::here("R", "00_setup.R"))

# ---------- Helpers ----------
strip_pref <- function(x) { x <- as.character(x); sub("^[a-zA-Z]__", "", x) }

goods_coverage <- function(vec){
  tot <- sum(vec); if (tot == 0) return(NA_real_)
  1 - (sum(vec == 1) / tot)
}
richness_fun <- function(vec) sum(vec > 0)
prop_topN <- function(vec, N = 5){
  tot <- sum(vec); if (tot == 0) return(NA_real_)
  v <- sort(vec, decreasing = TRUE)
  sum(v[seq_len(min(N, length(v)))]) / tot
}

# ---------- 1) Loader for one year ----------
load_one_year <- function(asv_path, meta_path, year_label) {
  
  raw  <- read.csv(asv_path, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- readr::read_csv(meta_path, show_col_types = FALSE)
  
  # ---- SAFELY convert metadata to base data.frame with rownames ----
  if (!("SampleID" %in% names(meta))) stop("[", year_label, "] metadata missing SampleID column.")
  meta <- as.data.frame(meta)
  meta$SampleID <- as.character(meta$SampleID)
  if (anyDuplicated(meta$SampleID)) stop("[", year_label, "] duplicated SampleID in metadata.")
  rownames(meta) <- meta$SampleID
  meta$SampleID <- NULL
  
  # ---- TAXA IDs (prefix by year; ASVs not comparable across years) ----
  if (!("ASV" %in% names(raw))) stop("[", year_label, "] No ASV column found in ASV table.")
  raw$ASV <- as.character(raw$ASV)
  if (anyDuplicated(raw$ASV)) stop("[", year_label, "] Duplicated ASV IDs in ASV column.")
  taxa_ids <- paste0(year_label, "_", raw$ASV)
  
  # taxonomy columns
  tax_cols <- intersect(colnames(raw), c("Kingdom","Phylum","Class","Order","Family","Genus","Species"))
  if (length(tax_cols) < 1) stop("[", year_label, "] No taxonomy columns found.")
  
  # sample columns
  samp_cols <- setdiff(colnames(raw), c("ASV", tax_cols))
  if (length(samp_cols) < 1) stop("[", year_label, "] No sample count columns found.")
  
  # ---- taxonomy df (base data.frame, rownames = taxa_ids) ----
  tax_df <- raw[, tax_cols, drop = FALSE]
  tax_df <- as.data.frame(tax_df, stringsAsFactors = FALSE)
  for (nm in colnames(tax_df)) tax_df[[nm]] <- strip_pref(tax_df[[nm]])
  rownames(tax_df) <- taxa_ids
  
  # ---- counts matrix (rownames = taxa_ids) ----
  otu_mat <- as.matrix(raw[, samp_cols, drop = FALSE])
  suppressWarnings(storage.mode(otu_mat) <- "numeric")
  otu_mat[is.na(otu_mat)] <- 0
  rownames(otu_mat) <- taxa_ids
  
  # ---- HARD sanity check before continuing ----
  if (!identical(rownames(otu_mat), rownames(tax_df))) {
    stop("[", year_label, "] OTU and TAX rownames do not match. ",
         "OTU example: ", paste(head(rownames(otu_mat), 3), collapse = ", "), " | ",
         "TAX example: ", paste(head(rownames(tax_df), 3), collapse = ", "))
  }
  
  # ---- Align samples to metadata ----
  common <- intersect(colnames(otu_mat), rownames(meta))
  if (length(common) == 0) stop("[", year_label, "] No overlapping samples between counts and metadata.")
  
  otu_mat <- otu_mat[, common, drop = FALSE]
  meta    <- meta[common, , drop = FALSE]
  
  # ---- Prefix SAMPLE IDs by year ----
  new_names <- paste0(year_label, "_", colnames(otu_mat))
  colnames(otu_mat) <- new_names
  rownames(meta)    <- new_names
  
  # ---- Build phyloseq (now guaranteed consistent) ----
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(otu_mat, taxa_are_rows = TRUE),
    phyloseq::tax_table(as.matrix(tax_df)),
    phyloseq::sample_data(meta)
  )
  
  # ---- Tidy sample_data (unchanged from your version) ----
  sdf <- as(phyloseq::sample_data(ps), "data.frame")
  sdf$SampleID <- rownames(sdf)
  
  required_cols <- c("Field","Plot","Cultivar","Treatment")
  missing_cols  <- setdiff(required_cols, colnames(sdf))
  if (length(missing_cols) > 0) stop("[", year_label, "] Missing required metadata columns: ",
                                     paste(missing_cols, collapse = ", "))
  
  sdf <- sdf %>%
    dplyr::mutate(
      Field_chr    = stringr::str_trim(as.character(Field)),
      Cultivar_chr = stringr::str_squish(as.character(Cultivar)),
      Treatment    = factor(Treatment, levels = c("flower","fruit set","ripening","asymptomatic","rotten")),
      Field        = factor(Field_chr),
      Plot         = factor(Plot),
      Cultivar     = factor(Cultivar_chr),
      Year         = factor(year_label),
      FieldID      = factor(paste(Year, Field, Plot, sep = ":"))
    ) %>%
    dplyr::select(-Field_chr, -Cultivar_chr)
  
  if (any(is.na(sdf$Treatment))) {
    warning("[", year_label, "] Some Treatment values became NA after factoring. Check labels in metadata.")
  }
  
  rownames(sdf) <- sdf$SampleID
  phyloseq::sample_data(ps) <- phyloseq::sample_data(sdf)
  
  ps
}

# ---------- 2) QC ----------
qc_one_year <- function(ps,
                        target_keep_overall = 0.90,
                        target_keep_by_trt  = 0.85,
                        min_floor = 20L,
                        max_floor = 200L,
                        min_goods_cov = 0.80,
                        min_richness  = 2L,
                        dom_warn_thr  = 0.98) {
  
  otu_mat <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) otu_mat <- t(otu_mat)
  
  qc_core <- tibble::tibble(
    SampleID = colnames(otu_mat),
    Depth    = colSums(otu_mat),
    Richness = apply(otu_mat, 2, richness_fun),
    GoodsCov = apply(otu_mat, 2, goods_coverage),
    PropTop5 = apply(otu_mat, 2, prop_topN, N = 5)
  )
  
  sdf_now <- as(sample_data(ps), "data.frame")
  sdf_now$SampleID <- rownames(sdf_now)
  qc_tbl <- dplyr::left_join(qc_core, sdf_now, by = "SampleID")
  
  # adaptive depth thresholds
  n <- nrow(qc_tbl)
  idx_overall <- ceiling((1 - target_keep_overall) * n)
  min_reads_overall <- if (idx_overall < 1) 0L else sort(qc_tbl$Depth)[idx_overall]
  min_reads_overall <- as.integer(max(min_floor, min(max_floor, min_reads_overall, na.rm = TRUE), na.rm = TRUE))
  
  per_trt <- qc_tbl %>%
    dplyr::group_by(Treatment) %>%
    dplyr::summarise(
      n_trt = dplyr::n(),
      thr_raw = {
        idx <- ceiling((1 - target_keep_by_trt) * n_trt)
        if (idx < 1) 0L else sort(Depth)[idx]
      },
      .groups = "drop"
    ) %>%
    dplyr::mutate(thr_trt = pmax(min_floor, pmin(max_floor, as.integer(thr_raw))))
  
  qc_tbl <- qc_tbl %>%
    dplyr::left_join(per_trt %>% dplyr::select(Treatment, thr_trt), by = "Treatment") %>%
    dplyr::mutate(min_reads = ifelse(is.na(thr_trt), min_reads_overall, pmax(min_reads_overall, thr_trt)))
  
  depth_med <- median(qc_tbl$Depth, na.rm = TRUE)
  depth_mad <- mad(qc_tbl$Depth, center = depth_med, constant = 1.4826, na.rm = TRUE)
  high_depth_cut <- depth_med + 4 * depth_mad
  
  qc_tbl <- qc_tbl %>%
    dplyr::mutate(
      GoodsCov       = ifelse(Depth < 200, NA_real_, GoodsCov),
      Fail_DepthRule = Depth < min_reads,
      Warn_Coverage  = !is.na(GoodsCov) & GoodsCov < min_goods_cov,
      Warn_Richness  = Richness < min_richness,
      Warn_Dominance = PropTop5 > dom_warn_thr,
      Warn_HighDepth = Depth > high_depth_cut,
      QC_Fail        = Fail_DepthRule,
      QC_Warn        = !QC_Fail & (Warn_Coverage | Warn_Richness | Warn_Dominance | Warn_HighDepth)
    )
  
  fail_ids <- qc_tbl %>% dplyr::filter(QC_Fail) %>% dplyr::pull(SampleID)
  ps_qc <- prune_samples(!(sample_names(ps) %in% fail_ids), ps)
  ps_qc <- prune_taxa(taxa_sums(ps_qc) > 0, ps_qc)
  
  if (any(sample_sums(ps_qc) == 0)) {
    ps_qc <- prune_samples(sample_sums(ps_qc) > 0, ps_qc)
    ps_qc <- prune_taxa(taxa_sums(ps_qc) > 0, ps_qc)
  }
  
  sd_qc <- as(sample_data(ps_qc), "data.frame")
  sd_qc$SampleID <- rownames(sd_qc)
  sd_qc$logDepth <- log10(sample_sums(ps_qc) + 1)
  rownames(sd_qc) <- sd_qc$SampleID
  sample_data(ps_qc) <- sample_data(sd_qc)
  
  list(ps_qc = ps_qc, qc_tbl = qc_tbl)
}

# ---------- Run ----------
ps_2023 <- load_one_year(paths$data$asv_2023, paths$data$meta_2023, "2023")
ps_2024 <- load_one_year(paths$data$asv_2024, paths$data$meta_2024, "2024")

qc_2023 <- qc_one_year(ps_2023, min_floor = 50L, max_floor = 120L)
qc_2024 <- qc_one_year(ps_2024, min_floor = 50L, max_floor = 120L)

phy_all <- merge_phyloseq(qc_2023$ps_qc, qc_2024$ps_qc)

# Save canonical object for the repo
saveRDS(phy_all, paths$rds$phyloseq_full)
message("Saved: ", paths$rds$phyloseq_full)
saveRDS(phy_all, here::here("data","processed","phyloseq_all_qc.rds"))