# R/03_alpha_diversity.R
source(here::here("R","00_setup.R"))
dir.create(here::here("outputs","models"),  recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("outputs","tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("outputs","figures"), recursive = TRUE, showWarnings = FALSE)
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

# ===============================
# Negative binomial mixed model
# ===============================

fit_nb <- glmer.nb(
  Observed ~ Cultivar * Treatment +
    (1 | Field) +
    (1 | Field:Plot) +
    (1 | Field:Plot:Treatment) +
    (1 | Field:Plot:Treatment:Year),
  data = alpha_df2,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 10000)
  )
)

# -------------------------------
# Save model object
# -------------------------------
saveRDS(
  fit_nb,
  here::here("outputs", "models", "alpha_nb_model.rds")
)

# -------------------------------
# ANOVA table
# -------------------------------
anova_nb <- car::Anova(fit_nb)

readr::write_csv(
  as.data.frame(anova_nb),
  here::here("outputs", "tables", "alpha_nb_anova.csv")
)

# -------------------------------
# Model summary (tidy)
# -------------------------------
tidy_nb <- broom.mixed::tidy(fit_nb, effects = "fixed")

readr::write_csv(
  tidy_nb,
  here::here("outputs", "tables", "alpha_nb_fixed_effects.csv")
)

# ===============================
# Estimated marginal means (EMMs)
# ===============================
library(emmeans)

# Marginal means across Cultivar (and across random effects)
emm_trt <- emmeans(fit_nb, ~ Treatment, type = "response")  # response scale for counts

# Save EMMs
emm_tbl <- as.data.frame(emm_trt)
readr::write_csv(
  emm_tbl,
  here::here("outputs", "tables", "alpha_nb_emmeans_treatment.csv")
)

# Pairwise comparisons among stages (multiple-testing corrected)
pairs_tbl <- as.data.frame(pairs(emm_trt, adjust = "tukey"))
readr::write_csv(
  pairs_tbl,
  here::here("outputs", "tables", "alpha_nb_emmeans_treatment_pairs_tukey.csv")
)

# Compact letter display (grouping letters a/b/c)
cld_tbl <- as.data.frame(multcomp::cld(emm_trt, adjust = "tukey", Letters = letters))
readr::write_csv(
  cld_tbl,
  here::here("outputs", "tables", "alpha_nb_emmeans_treatment_cld.csv")
)
# -------------------------------
# Diagnostics
# -------------------------------
sim_nb <- DHARMa::simulateResiduals(fit_nb, n = 1000)

png(
  here::here("outputs", "figures", "alpha_nb_residual_diagnostics.png"),
  width = 2400, height = 2000, res = 300
)
plot(sim_nb)
dev.off()

# optional tests
disp <- DHARMa::testDispersion(sim_nb)
zi   <- DHARMa::testZeroInflation(sim_nb)
out  <- DHARMa::testOutliers(sim_nb)

readr::write_csv(
  data.frame(
    test = c("dispersion", "zero_inflation", "outliers"),
    p_value = c(disp$p.value, zi$p.value, out$p.value)
  ),
  here::here("outputs", "tables", "alpha_nb_dharma_tests.csv")
)


message("Alpha diversity NB model: DONE")