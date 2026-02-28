# R/02_finalize_phyloseq.R
source(here::here("R","00_setup.R"))

phy_all <- readRDS(here::here("data","processed","phyloseq_all_qc.rds"))

# ---------- Clean sample_data ----------
meta <- as(sample_data(phy_all), "data.frame") %>%
  dplyr::mutate(
    Cultivar  = stringr::str_squish(as.character(Cultivar)),
    Treatment = stringr::str_squish(as.character(Treatment)),
    Field     = stringr::str_squish(as.character(Field)),
    Plot      = stringr::str_squish(as.character(Plot)),
    Year      = stringr::str_squish(as.character(Year))
  )

# Drop unused varieties
drop_var <- c("High Rot", "Organic")
keep_id  <- rownames(meta)[!(meta$Cultivar %in% drop_var)]

phy_use <- phyloseq::prune_samples(sample_names(phy_all) %in% keep_id, phy_all)
phy_use <- phyloseq::prune_taxa(taxa_sums(phy_use) > 0, phy_use)

# Rebuild sample_data
sd_use <- as(sample_data(phy_use), "data.frame") %>%
  dplyr::mutate(
    Cultivar  = droplevels(factor(stringr::str_squish(Cultivar))),
    Treatment = droplevels(factor(stringr::str_squish(Treatment),
                                  levels = c("flower","fruit set","ripening","asymptomatic","rotten"))),
    Field     = droplevels(factor(stringr::str_squish(Field))),
    Plot      = droplevels(factor(stringr::str_squish(Plot))),
    Year      = droplevels(factor(stringr::str_squish(Year)))
  )

sd_use$SampleID <- rownames(sd_use)
sd_use$logDepth <- log10(sample_sums(phy_use) + 1L)

rownames(sd_use) <- sd_use$SampleID
sample_data(phy_use) <- sample_data(sd_use)

# Save canonical analysis object
saveRDS(phy_use, here::here("data","processed","phyloseq_full.rds"))

message("Saved: phyloseq_full.rds")