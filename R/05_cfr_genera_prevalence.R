# R/05_cfr_genera_prevalence.R
source(here::here("R","00_setup.R"))

phy_use <- readRDS(here::here("data","processed","phyloseq_full.rds"))

# CFR genera list 
cfr_genera <- c("Coleophoma","Colletotrichum","Diaporthe","Phyllosticta",
                "Physalospora","Godronia","Allantophomopsiella")

df_long <- phyloseq::psmelt(phy_use) %>%
  dplyr::filter(!is.na(Genus), Genus != "") %>%
  dplyr::mutate(
    Treatment = factor(Treatment, levels = c("flower","fruit set","ripening","asymptomatic","rotten")),
    CFR_status = dplyr::if_else(Genus %in% cfr_genera, "CFR-associated", "Non-CFR")
  )

n_stage <- df_long %>%
  dplyr::distinct(Sample, Treatment) %>%
  dplyr::count(Treatment, name = "n_samples")

prev_genus <- df_long %>%
  dplyr::filter(Abundance > 0) %>%
  dplyr::distinct(Sample, Treatment, Genus, CFR_status) %>%
  dplyr::count(Genus, CFR_status, Treatment, name = "n_detect") %>%
  dplyr::left_join(n_stage, by = "Treatment") %>%
  dplyr::mutate(prevalence = n_detect / n_samples)

prev_summary <- prev_genus %>%
  dplyr::group_by(CFR_status, Treatment) %>%
  dplyr::summarise(
    mean_prev = mean(prevalence),
    se_prev   = if (dplyr::n() > 1) sd(prevalence) / sqrt(dplyr::n()) else 0,
    .groups   = "drop"
  ) %>%
  dplyr::mutate(CFR_status = factor(CFR_status, levels = c("Non-CFR","CFR-associated")))

readr::write_csv(prev_genus,    here::here("outputs","tables","genus_prevalence_by_stage.csv"))
readr::write_csv(prev_summary, here::here("outputs","tables","genus_prevalence_summary.csv"))

p_prev <- ggplot(prev_summary, aes(x = Treatment, y = mean_prev, group = CFR_status)) +
  geom_point(size = 3) +
  geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = mean_prev - se_prev, ymax = mean_prev + se_prev), width = 0.15) +
  facet_wrap(~CFR_status, nrow = 1) +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, face = "bold")) +
  labs(x = NULL, y = "Mean genus prevalence (± SE)")

ggsave(
  filename = here::here("outputs","figures","CFR_genera_prevalence_mean_by_stage.png"),
  plot     = p_prev,
  width    = 10,
  height   = 4,
  dpi      = 400
)