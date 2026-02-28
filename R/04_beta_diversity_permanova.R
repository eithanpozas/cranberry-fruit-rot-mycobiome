# R/04_beta_diversity_permanova.R
source(here::here("R","00_setup.R"))

phy_use <- readRDS(here::here("data","processed","phyloseq_full.rds"))

# -------------------------
# Hellinger transform (sqrt relative abundance)
# -------------------------
phy_rel <- phyloseq::transform_sample_counts(phy_use, function(x) x / sum(x))
phy_hel <- phyloseq::transform_sample_counts(phy_rel, sqrt)
phy_hel <- phyloseq::prune_taxa(phyloseq::taxa_sums(phy_hel) > 0, phy_hel)

# metadata dataframe aligned to samples
meta_qc <- as(sample_data(phy_hel), "data.frame")
meta_qc$SampleID <- rownames(meta_qc)

# scale logDepth
stopifnot("logDepth" %in% names(meta_qc))
meta_qc$logDepth_sc <- as.numeric(scale(meta_qc$logDepth))

# create FieldID / PlotID if not present
if (!("FieldID" %in% names(meta_qc))) {
  meta_qc$FieldID <- interaction(meta_qc$Year, meta_qc$Field, drop = TRUE, lex.order = TRUE)
}
if (!("PlotID" %in% names(meta_qc))) {
  meta_qc$PlotID <- interaction(meta_qc$Year, meta_qc$Field, meta_qc$Plot, drop = TRUE, lex.order = TRUE)
}

# enforce treatment order
meta_qc$Treatment <- factor(meta_qc$Treatment,
                            levels = c("flower","fruit set","ripening","asymptomatic","rotten"))

# -------------------------
# PCoA plots by year (Treatment colors)
# -------------------------
okabe_ito <- c(
  "flower"       = "#6EC5AA",
  "fruit set"    = "#FC936A",
  "ripening"     = "#93A5CE",
  "asymptomatic" = "#E890C6",
  "rotten"       = "#ABDA5D"
)

shape_vals <- c("flower" = 16, "fruit set" = 17, "ripening" = 15, "asymptomatic" = 18, "rotten" = 8)

ord_pcoa_year_treatment <- function(ps_hel, year_chr) {
  sdat <- as(sample_data(ps_hel), "data.frame")
  keep <- sdat$Year == year_chr
  ps   <- prune_samples(keep, ps_hel)
  ps   <- prune_taxa(taxa_sums(ps) > 0, ps)
  
  dist <- phyloseq::distance(ps, method = "bray")
  ord  <- ordinate(ps, method = "PCoA", distance = dist)
  
  sc <- as.data.frame(ord$vectors)[, 1:2, drop = FALSE]
  colnames(sc) <- c("Axis.1", "Axis.2")
  sc$SampleID  <- rownames(sc)
  
  meta_sub <- as(sample_data(ps), "data.frame")
  meta_sub$SampleID <- rownames(meta_sub)
  sc <- dplyr::left_join(sc, meta_sub, by = "SampleID")
  
  v1 <- round(100 * ord$values$Relative_eig[1], 1)
  v2 <- round(100 * ord$values$Relative_eig[2], 1)
  
  plt <- ggplot(sc, aes(Axis.1, Axis.2, color = Treatment, shape = Treatment)) +
    geom_point(size = 2.2, alpha = 0.85) +
    stat_ellipse(aes(group = Treatment), type = "norm", level = 0.95, linewidth = 0.75, alpha = 0.6) +
    scale_color_manual(values = okabe_ito) +
    scale_shape_manual(values = shape_vals) +
    annotate("text", x = min(sc$Axis.1, na.rm = TRUE), y = max(sc$Axis.2, na.rm = TRUE),
             label = year_chr, hjust = 0, vjust = 1, fontface = "bold", size = 5) +
    theme_classic(base_size = 13) +
    theme(axis.title = element_text(face = "bold")) +
    labs(x = sprintf("PCoA1 (%.1f%%)", v1), y = sprintf("PCoA2 (%.1f%%)", v2))
  
  plt
}

p23 <- ord_pcoa_year_treatment(phy_hel, "2023")
p24 <- ord_pcoa_year_treatment(phy_hel, "2024")

p_pcoa <- (p23 | p24) +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(
  filename = here::here("outputs","figures","PCoA_BrayCurtis_Hellinger_byYear.png"),
  plot     = p_pcoa,
  width    = 10,
  height   = 5,
  dpi      = 400
)

# -------------------------
# PERMANOVA (overall)
# -------------------------
dist_all <- phyloseq::distance(phy_hel, method = "bray")

# permutations with blocking by FieldID
perm_all <- permute::how(nperm = 999)
permute::setBlocks(perm_all) <- meta_qc$FieldID

cat("\n--- PERMANOVA (overall; Bray; blocks = FieldID) ---\n")
permanova_fit <- vegan::adonis2(
  dist_all ~ logDepth_sc +
    Cultivar +
    Field +
    Field:Plot +
    Treatment + Cultivar:Treatment + Field:Treatment + Field:Plot:Treatment +
    Year + Cultivar:Year + Field:Year + Field:Plot:Year + Treatment:Year + Cultivar:Treatment:Year,
  data = meta_qc,
  permutations = perm_all,
  by = "terms"
)
print(permanova_fit)

# Save PERMANOVA table
permanova_df <- as.data.frame(permanova_fit)
permanova_df$Term <- rownames(permanova_df)
readr::write_csv(permanova_df, here::here("outputs","tables","PERMANOVA_bray_hellinger_terms.csv"))

# -------------------------
# Dispersion checks (betadisper)
# -------------------------
bd_year <- vegan::betadisper(dist_all, group = meta_qc$Year, type = "centroid")
bd_trt  <- vegan::betadisper(dist_all, group = meta_qc$Treatment, type = "centroid")

bd_year_anova <- anova(bd_year)
bd_trt_anova  <- anova(bd_trt)

writeLines(capture.output(bd_year_anova), con = here::here("outputs","tables","betadisper_year.txt"))
writeLines(capture.output(bd_trt_anova),  con = here::here("outputs","tables","betadisper_treatment.txt"))

cat("\n--- Dispersion test (Year) ---\n");     print(bd_year_anova)
cat("\n--- Dispersion test (Treatment) ---\n"); print(bd_trt_anova)