# R/03_alpha_diversity.R
source(here::here("R","00_setup.R"))

phy_use <- readRDS(here::here("data","processed","phyloseq_full.rds"))

# ---------- Alpha ----------
alpha_raw <- microbiome::alpha(
  phy_use,
  index = c("observed","shannon","simpson","dominance","chao1")
) %>% as.data.frame()

alpha_raw$SampleID <- rownames(alpha_raw)

get_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

col_shannon   <- get_col(alpha_raw, c("diversity_shannon","shannon"))
col_observed  <- get_col(alpha_raw, c("observed","richness_observed"))
col_dom_simp  <- get_col(alpha_raw, c("dominance_simpson","dominance"))
col_even_simp <- get_col(alpha_raw, c("evenness_simpson"))
col_chao1     <- get_col(alpha_raw, c("richness_chao1","chao1"))

sd_use <- as(sample_data(phy_use), "data.frame")
sd_use$SampleID <- rownames(sd_use)

alpha_df <- alpha_raw %>%
  dplyr::transmute(
    SampleID = .data$SampleID,
    Shannon  = .data[[col_shannon]],
    Observed = .data[[col_observed]],
    Simpson  = 1 - .data[[col_dom_simp]],
    Chao1    = .data[[col_chao1]]
  ) %>%
  dplyr::left_join(
    sd_use %>%
      dplyr::select(SampleID, logDepth, Treatment, Cultivar, Field, Plot, Year),
    by = "SampleID"
  )

# Shared cultivars across years
tab_vy <- with(alpha_df, table(Cultivar, Year))
var_both <- rownames(tab_vy)[rowSums(tab_vy > 0) == ncol(tab_vy)]
alpha_df2 <- alpha_df %>% dplyr::filter(Cultivar %in% var_both)

# Save tables
readr::write_csv(alpha_df,  here::here("outputs","tables","alpha_df_all.csv"))
readr::write_csv(alpha_df2, here::here("outputs","tables","alpha_df_shared_cultivars.csv"))

# ---------- Shannon plot ----------
p_shannon <- ggplot(alpha_df2, aes(Treatment, Shannon, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.45) +
  facet_wrap(~Year) +
  theme_minimal()

ggsave(here::here("outputs","figures","alpha_shannon_by_year.png"),
       p_shannon, width = 8, height = 4, dpi = 300)

# ---------- Observed plot ----------
p_obs <- ggplot(alpha_df2, aes(Treatment, Observed, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.45) +
  facet_wrap(~Year) +
  theme_minimal()

ggsave(here::here("outputs","figures","alpha_observed_by_year.png"),
       p_obs, width = 8, height = 4, dpi = 300)