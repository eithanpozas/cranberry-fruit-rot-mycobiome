# R/06_ancombc_asymptomatic_vs_rotten.R
source(here::here("R","00_setup.R"))

phy_use <- readRDS(here::here("data","processed","phyloseq_full.rds"))

# Keep only asymptomatic vs rotten
phy_mr <- subset_samples(phy_use, Treatment %in% c("asymptomatic", "rotten"))
phy_mr <- prune_taxa(taxa_sums(phy_mr) > 0, phy_mr)

# extract taxonomy
tax_df <- as.data.frame(tax_table(phy_mr)) %>%
  tibble::rownames_to_column("ASV")

# pick most resolved taxonomy label
tax_df <- tax_df %>%
  dplyr::mutate(
    Best_taxon = dplyr::case_when(
      !is.na(Genus)  & Genus  != "" ~ paste0("g__", Genus),
      !is.na(Family) & Family != "" ~ paste0("f__", Family),
      !is.na(Order)  & Order  != "" ~ paste0("o__", Order),
      !is.na(Class)  & Class  != "" ~ paste0("c__", Class),
      !is.na(Phylum) & Phylum != "" ~ paste0("p__", Phylum),
      TRUE                          ~ "Unclassified_low_confidence"
    )
  )

# extract count table
otu <- as(otu_table(phy_mr), "matrix")
if (!taxa_are_rows(phy_mr)) otu <- t(otu)
otu <- as.data.frame(otu) %>% tibble::rownames_to_column("ASV")

# aggregate by Best_taxon
otu_agg <- otu %>%
  dplyr::left_join(tax_df %>% dplyr::select(ASV, Best_taxon), by = "ASV") %>%
  dplyr::select(-ASV) %>%
  dplyr::group_by(Best_taxon) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), sum), .groups = "drop")

otu_best <- otu_agg %>%
  tibble::column_to_rownames("Best_taxon") %>%
  as.matrix()

tax_best <- tax_df %>%
  dplyr::select(Best_taxon, Genus, Family, Order, Class, Phylum) %>%
  dplyr::distinct(Best_taxon, .keep_all = TRUE) %>%
  tibble::column_to_rownames("Best_taxon") %>%
  as.matrix()

tax_best <- tax_best[rownames(otu_best), , drop = FALSE]

phy_mr_best <- phyloseq(
  otu_table(otu_best, taxa_are_rows = TRUE),
  tax_table(tax_best),
  sample_data(sample_data(phy_mr))
)
phy_mr_best <- prune_taxa(taxa_sums(phy_mr_best) > 0, phy_mr_best)

# treatment reference level
sample_data(phy_mr_best)$Treatment <- droplevels(sample_data(phy_mr_best)$Treatment)
sample_data(phy_mr_best)$Treatment <- relevel(sample_data(phy_mr_best)$Treatment, ref = "asymptomatic")

# Run ANCOM-BC2
res_best <- ANCOMBC::ancombc2(
  data         = phy_mr_best,
  tax_level    = NULL,            
  fix_formula  = "Treatment + Year",
  group        = "Treatment",
  p_adj_method = "BH",
  prv_cut      = 0.05,
  lib_cut      = 100,
  struc_zero   = TRUE,
  neg_lb       = TRUE,
  alpha        = 0.05,
  global       = FALSE
)

res_tab <- res_best$res
readr::write_csv(res_tab, here::here("outputs","tables","ANCOMBC_asymptomatic_vs_rotten_RAW.csv"))

tax_out <- as.data.frame(tax_table(phy_mr_best)) %>% tibble::rownames_to_column("taxon")

ancom_final <- res_tab %>%
  dplyr::left_join(tax_out, by = "taxon") %>%
  dplyr::transmute(
    Feature = taxon,
    Genus, Family, Order, Class, Phylum,
    logFC_rotten_vs_asymptomatic = lfc_Treatmentrotten,
    q_val = q_Treatmentrotten,
    direction = ifelse(logFC_rotten_vs_asymptomatic > 0,
                       "Higher in rotten", "Higher in asymptomatic")
  ) %>%
  dplyr::arrange(q_val)

readr::write_csv(ancom_final, here::here("outputs","tables","ANCOMBC_asymptomatic_vs_rotten_FINAL.csv"))

# Lollipop plot
plot_df <- ancom_final %>%
  dplyr::filter(q_val < 0.05) %>%
  dplyr::mutate(
    Direction = ifelse(logFC_rotten_vs_asymptomatic > 0, "Rotten-enriched", "asymptomatic-enriched"),
    Taxon_lab = Feature
  ) %>%
  dplyr::filter(Feature != "p__Ascomycota") %>%
  dplyr::arrange(logFC_rotten_vs_asymptomatic) %>%
  dplyr::mutate(Taxon_lab = factor(Taxon_lab, levels = Taxon_lab),
                lfc = as.numeric(logFC_rotten_vs_asymptomatic),
                q_val = as.numeric(q_val))

p_lollipop <- ggplot(plot_df,
                     aes(x = lfc, y = Taxon_lab, color = Direction)) +
  geom_segment(aes(x = 0, xend = lfc, yend = Taxon_lab), linewidth = 1) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("Rotten-enriched" = "#D55E00",
                                "asymptomatic-enriched" = "#0072B2")) +
  theme_classic(base_size = 13) +
  theme(axis.text.y = element_text(size = 11, face = "bold"),
        axis.text.x = element_text(face = "bold"),
        axis.title.x = element_text(face = "bold"),
        legend.position = "top") +
  labs(x = "Log fold change (rotten vs asymptomatic)", y = NULL, color = NULL)

p_lollipop_annot <- p_lollipop +
  geom_text(aes(label = paste0("q=", signif(q_val, 2))),
            hjust = ifelse(plot_df$lfc > 0, -0.15, 1.15),
            size = 4) +
  expand_limits(x = max(abs(plot_df$lfc), na.rm = TRUE) * 1.2 * c(-1, 1))

ggsave(
  filename = here::here("outputs","figures","ANCOMBC_lollipop_asymptomatic_vs_rotten.png"),
  plot     = p_lollipop_annot,
  width    = 8,
  height   = 5,
  dpi      = 600
)