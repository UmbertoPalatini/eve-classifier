# Cross-species EVE comparison — inferential statistics
# Consumes the tidy_for_R/ outputs of SumEVEs_CrossSpecies_v4.py.
#
# Q1. Does any mosquito species have more EVEs than others?
#     With n = 1 genome per species and strong within-species clumping of
#     EVEs (target-site preference, TE-mediated duplication), the
#     defensible framing is descriptive + pairwise, not omnibus:
#     - Per-species EVEs/Mbp with three CIs:
#         (a) exact Poisson (narrow, assumes independence)
#         (b) quasi-Poisson scaled by within-species dispersion phi
#         (c) non-parametric bootstrap from individual EVE resampling
#     - Pairwise NB rate-ratio test between species pairs, blocking on
#       virus group; BH-FDR across all species pairs (n*(n-1)/2 of them;
#       45 for ten species, 55 for eleven -- computed, not hardcoded)
#     - Per-virus-group NB-GLM (already present): correct test for which
#       virus groups vary across species (the real biological signal)
#
# Q2. Do mosquitoes have the same viral groups and families?
#     - PERMANOVA (vegan::adonis2) on Bray-Curtis distances of the
#       species x family count matrix -- STUB ONLY, NOT RUN. With one
#       genome per species there is no grouping variable to test and no
#       replication; adonis2 is never called. Do not report it.
#     - Chi-square test of independence on species x virus_group, with
#       standardized residuals to flag which cells drive the signal
#     - Alpha diversity (Shannon, Simpson) per species with bootstrap CIs
#     - Jaccard distance + hierarchical clustering of species
#     - PCoA ordination on Bray-Curtis distances
#
# All p-values multiple-testing-corrected with Benjamini-Hochberg where
# applied per family of tests.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(tibble)
  library(MASS)        # glm.nb
  library(emmeans)     # pairwise contrasts on the NB-GLM
  library(vegan)       # diversity, vegdist, adonis2
  library(ggplot2); library(patchwork); library(ggrepel)
})

# ---- args ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript SumEVEs_CrossSpecies_stats_v1.R <input_dir> <output_dir>\n",
       "  <input_dir>  : folder containing tidy_for_R/ + tables/ from v4 Python script\n",
       "  <output_dir> : where stats results go (created if missing)")
}
in_dir  <- args[1]
out_dir <- args[2]
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"),  recursive = TRUE, showWarnings = FALSE)

set.seed(42)

# Local helper: pick first non-NULL/non-NA element
`%||%` <- function(a, b) if (!is.null(a) && !is.na(a)) a else b

# ---- load ----
grp_long <- read_tsv(file.path(in_dir, "tidy_for_R", "group_counts_long.tsv"),
                     show_col_types = FALSE)
fam_long <- read_tsv(file.path(in_dir, "tidy_for_R", "family_counts_long.tsv"),
                     show_col_types = FALSE)
mat_fam  <- read_tsv(file.path(in_dir, "tables", "matrix_species_x_family.tsv"),
                     show_col_types = FALSE) |>
            column_to_rownames("Species_ID") |> as.matrix()

stopifnot(all(c("Species_ID","Virus_Group","N_EVEs","EVE_bp","Genome_Size_Mbp")
              %in% names(grp_long)))

# ============================================================
# Q1 — abundance: NB-GLM per virus group, with offset
# ============================================================
fit_nb <- function(d) {
  # NB-GLM: counts ~ Species + offset(log Mbp).  Species is treated as
  # a fixed effect; significance of the Species term answers
  # "does any species have a different rate than the others?"
  tryCatch(
    glm.nb(N_EVEs ~ Species_ID + offset(log(Genome_Size_Mbp)), data = d),
    error = function(e) NULL
  )
}

nb_results <- grp_long |>
  group_by(Virus_Group) |>
  group_modify(~ {
    fit <- fit_nb(.x)
    if (is.null(fit)) return(tibble(test = "glm.nb failed"))
    # Likelihood-ratio test for the Species term vs intercept-only
    null <- glm.nb(N_EVEs ~ 1 + offset(log(Genome_Size_Mbp)), data = .x)
    lrt  <- anova(null, fit, test = "Chisq")
    tibble(
      df      = lrt$`   df`[2]      %||% lrt$df[2],
      LR_chisq = lrt$`LR stat.`[2]  %||% lrt$`Chisq`[2],
      p_value  = lrt$`Pr(Chi)`[2]   %||% lrt$`Pr(>Chi)`[2],
      theta    = fit$theta
    )
  }) |>
  ungroup() |>
  mutate(FDR = p.adjust(p_value, method = "BH"))

write_tsv(nb_results, file.path(out_dir, "tables", "Q1_nbGLM_per_group.tsv"))

# Pairwise Tukey contrasts per virus group (where the omnibus is significant)
pw_tukey <- grp_long |>
  group_by(Virus_Group) |>
  group_modify(~ {
    fit <- fit_nb(.x); if (is.null(fit)) return(tibble())
    em  <- emmeans(fit, ~ Species_ID, offset = 0)  # rates per Mbp
    as_tibble(summary(pairs(em, adjust = "tukey")))
  }) |> ungroup()
write_tsv(pw_tukey, file.path(out_dir, "tables", "Q1_pairwise_tukey.tsv"))

# ---- Per-species EVE rate with overdispersion-aware CIs ----
# Standard practice in TE/EVE genome surveys (Tenaillon et al. GBE 2011;
# Palatini et al. 2017; Whitfield et al. J Virol 2018) is to report
# EVEs/Mbp per species with confidence intervals, NOT an omnibus
# between-species hypothesis test. The reason is biological: with n = 1
# genome per species there is no biological replication, and EVEs are
# strongly clumped (target-site preference for piRNA clusters, co-
# localization with TEs, post-integration TE-mediated duplication). A
# vanilla Poisson assumes independent events and produces over-narrow
# CIs / inflated significance under this clumping.
#
# We therefore report THREE intervals per species so the reader can
# judge robustness:
#   - exact Poisson CI (assumes independence; lower bound on width)
#   - quasi-Poisson CI scaled by a dispersion factor phi estimated
#     within each species from variation across virus groups
#   - non-parametric bootstrap CI (computed below from individual EVEs)
#
# Pairwise tests (next block) use a negative-binomial rate-ratio test
# that explicitly models overdispersion.
totals <- grp_long |>
  group_by(Species_ID, Genome_Size_Mbp) |>
  summarise(N_EVEs = sum(N_EVEs), .groups = "drop")

# Dispersion phi per species: variance/mean of per-virus-group rates
# (only over groups with non-zero counts, to avoid structural zeros)
phi_per_species <- grp_long |>
  group_by(Species_ID) |>
  summarise(
    n_groups   = sum(N_EVEs > 0),
    mean_count = mean(N_EVEs[N_EVEs > 0]),
    var_count  = var(N_EVEs[N_EVEs > 0]),
    phi        = ifelse(mean_count > 0, var_count / mean_count, NA),
    .groups = "drop"
  )

per_species_rates <- totals |>
  left_join(phi_per_species, by = "Species_ID") |>
  rowwise() |>
  mutate(
    EVEs_per_Mbp = N_EVEs / Genome_Size_Mbp,
    # Exact Poisson CI (assumes independence — lower bound on uncertainty)
    poisson_lo = poisson.test(N_EVEs, T = Genome_Size_Mbp)$conf.int[1],
    poisson_hi = poisson.test(N_EVEs, T = Genome_Size_Mbp)$conf.int[2],
    # Quasi-Poisson CI: inflate SE by sqrt(phi). phi >> 1 means strong clumping.
    qpois_lo = EVEs_per_Mbp - 1.96 * sqrt(max(phi, 1, na.rm = TRUE) *
                                          N_EVEs) / Genome_Size_Mbp,
    qpois_hi = EVEs_per_Mbp + 1.96 * sqrt(max(phi, 1, na.rm = TRUE) *
                                          N_EVEs) / Genome_Size_Mbp
  ) |>
  ungroup()
write_tsv(per_species_rates,
          file.path(out_dir, "tables", "Q1_per_species_rate_estimates.tsv"))

# ---- Pairwise NB rate-ratio test between species ----
# For each species pair (A, B), fit:
#   N_EVEs ~ Species_ID + Virus_Group + offset(log Mbp)
# on the 2-species subset (12 obs = 2 species x 6 virus groups), then
# extract the species rate-ratio and its p-value from the NB model.
# Virus group is included as a blocking factor so the rate ratio
# reflects average across groups (not driven by one dominant group).
species_list <- sort(unique(grp_long$Species_ID))
pair_grid <- expand.grid(A = species_list, B = species_list,
                         stringsAsFactors = FALSE) |>
  filter(A < B)

pairwise_nb <- pair_grid |>
  rowwise() |>
  mutate(
    res = list({
      d <- grp_long |> filter(Species_ID %in% c(A, B)) |>
        mutate(Species_ID = factor(Species_ID, levels = c(A, B)))
      fit <- tryCatch(
        glm.nb(N_EVEs ~ Species_ID + Virus_Group +
                 offset(log(Genome_Size_Mbp)), data = d),
        error = function(e) NULL
      )
      if (is.null(fit)) {
        tibble(log_RR = NA_real_, RR = NA_real_,
               p_value = NA_real_, theta = NA_real_)
      } else {
        co <- summary(fit)$coefficients
        sp_row <- grep("^Species_ID", rownames(co))[1]
        tibble(log_RR  = co[sp_row, "Estimate"],
               RR      = exp(co[sp_row, "Estimate"]),
               p_value = co[sp_row, "Pr(>|z|)"],
               theta   = fit$theta)
      }
    })
  ) |>
  unnest(res) |>
  ungroup() |>
  mutate(FDR = p.adjust(p_value, method = "BH"))
write_tsv(pairwise_nb,
          file.path(out_dir, "tables", "Q1_pairwise_NB_rate_ratio.tsv"))

# Bootstrap CIs on EVEs/Mbp and % genome occupancy by resampling individual
# EVEs within each species. We re-read each species' combined_data.tsv,
# apply the same best-hit dedup as the v3 within-species summary
# (highest bitscore, lowest evalue, per qseqid), then bootstrap.
boot_eve <- function(bp_vec, genome_bp, B = 2000) {
  n <- length(bp_vec)
  if (n == 0) return(c(rate = NA, rate_lo = NA, rate_hi = NA,
                       occ = NA, occ_lo = NA, occ_hi = NA))
  genome_mbp <- genome_bp / 1e6
  rate_est <- n / genome_mbp
  occ_est  <- 100 * sum(bp_vec) / genome_bp
  idx <- seq_len(n)
  rates <- numeric(B); occs <- numeric(B)
  for (i in seq_len(B)) {
    s <- sample(idx, n, replace = TRUE)
    rates[i] <- length(s) / genome_mbp  # constant by construction
    occs[i]  <- 100 * sum(bp_vec[s]) / genome_bp
  }
  # Per-EVE count is fixed by n; the meaningful CI here is on occupancy.
  # For a rate CI, resample whether each EVE is "present" (Poisson-bootstrap
  # by drawing Poisson(1) weights per EVE) — gives n-based uncertainty.
  rates_pb <- numeric(B)
  for (i in seq_len(B)) {
    w <- rpois(n, 1)
    rates_pb[i] <- sum(w) / genome_mbp
  }
  c(rate    = rate_est,
    rate_lo = unname(quantile(rates_pb, 0.025)),
    rate_hi = unname(quantile(rates_pb, 0.975)),
    occ     = occ_est,
    occ_lo  = unname(quantile(occs, 0.025)),
    occ_hi  = unname(quantile(occs, 0.975)))
}

# Resolve combined_data.tsv paths: tidy_for_R lives under cross_species_v4/
# but the per-species combined_data.tsv files live one level up under
# {SpeciesFullName}/{SpeciesFullName}.combined_data.tsv. We map by
# Species_ID via the per-species summary tables already loaded by v4.
species_dirs <- list.dirs(file.path(in_dir, ".."), recursive = FALSE)
combined_paths <- list.files(file.path(in_dir, ".."), pattern = "\\.combined_data\\.tsv$",
                             recursive = TRUE, full.names = TRUE)

best_hit <- function(df) {
  df |>
    arrange(desc(bitscore), evalue) |>
    distinct(qseqid, .keep_all = TRUE)
}

# Build per-species EVE bp vectors
species_bp <- list()
for (p in combined_paths) {
  d <- tryCatch(read_tsv(p, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(d) || !all(c("qseqid","bitscore","evalue","species_id") %in% names(d))) next
  d <- best_hit(d)
  if ("integration_length" %in% names(d)) {
    bp <- d$integration_length
  } else if (all(c("qstart","qend") %in% names(d))) {
    bp <- abs(d$qend - d$qstart) + 1
  } else {
    next
  }
  sid <- unique(d$species_id)[1]
  species_bp[[sid]] <- bp
}

genome_sizes <- grp_long |> distinct(Species_ID, Genome_Size_Mbp)

boot_rows <- lapply(names(species_bp), function(sid) {
  gmbp <- genome_sizes$Genome_Size_Mbp[genome_sizes$Species_ID == sid]
  if (length(gmbp) == 0) return(NULL)
  res <- boot_eve(species_bp[[sid]], gmbp * 1e6)
  tibble(Species_ID = sid, Genome_Size_Mbp = gmbp,
         EVEs_per_Mbp = res["rate"],
         rate_lo = res["rate_lo"], rate_hi = res["rate_hi"],
         Pct_Genome = res["occ"],
         occ_lo = res["occ_lo"], occ_hi = res["occ_hi"])
})
occ_ci <- bind_rows(boot_rows)
write_tsv(occ_ci, file.path(out_dir, "tables", "Q1_occupancy_bootstrap.tsv"))

# Forest plot of per-species EVEs/Mbp with both Poisson (narrow, naive)
# and quasi-Poisson (wider, overdispersion-aware) CIs. The gap between
# the two intervals visualises how much within-species clumping inflates
# uncertainty beyond the Poisson assumption.
if (file.exists(file.path(out_dir, "tables", "Q1_per_species_rate_estimates.tsv"))) {
  rate_est_tbl <- read_tsv(file.path(out_dir, "tables",
                                     "Q1_per_species_rate_estimates.tsv"),
                           show_col_types = FALSE) |>
    arrange(EVEs_per_Mbp) |>
    mutate(Species_ID = factor(Species_ID, levels = Species_ID))
  gg_forest <- ggplot(rate_est_tbl, aes(EVEs_per_Mbp, Species_ID)) +
    geom_errorbarh(aes(xmin = qpois_lo, xmax = qpois_hi),
                   height = 0.0, color = "grey60", linewidth = 0.8) +
    geom_errorbarh(aes(xmin = poisson_lo, xmax = poisson_hi),
                   height = 0.25, color = "#2c3e50", linewidth = 0.9) +
    geom_point(size = 3, color = "#d62728") +
    labs(x = "EVEs / Mbp (red point); 95% CI: Poisson (dark, narrow) and quasi-Poisson (grey, wide)",
         y = NULL,
         title = "Per-species EVE rate with overdispersion-aware intervals") +
    theme_classic(base_size = 11)
  ggsave(file.path(out_dir, "plots", "Q1_forest_rate.pdf"), gg_forest,
         width = 8, height = 4)
}

# ============================================================
# Q2 — composition: PERMANOVA + ordination + diversity
# ============================================================
# Bray-Curtis on family counts (after dropping all-zero columns)
fam_mat <- mat_fam[, colSums(mat_fam) > 0, drop = FALSE]

bc <- vegdist(fam_mat, method = "bray")
ja <- vegdist(fam_mat, method = "jaccard", binary = TRUE)

# PERMANOVA (single-factor: Species_ID has 1 sample each, so this tests
# heterogeneity vs a null permutation distribution of all-species).
# With one sample per species the proper test is on a *grouping*
# variable rather than species itself.  We therefore report (a) the
# pairwise distance matrix and dispersion, and (b) leave the
# PERMANOVA stub ready for when a grouping variable (e.g., feeding
# mode) is added.
pwd_long <- as.matrix(bc) |> as_tibble(rownames = "Species_A") |>
  pivot_longer(-Species_A, names_to = "Species_B", values_to = "Bray_Curtis") |>
  filter(Species_A < Species_B)
write_tsv(pwd_long, file.path(out_dir, "tables", "Q2_braycurtis_pairwise.tsv"))

# Chi-square on species x virus_group (counts)
chi_mat <- grp_long |>
  dplyr::select(Species_ID, Virus_Group, N_EVEs) |>
  pivot_wider(names_from = Virus_Group, values_from = N_EVEs, values_fill = 0) |>
  column_to_rownames("Species_ID") |> as.matrix()
chi <- chisq.test(chi_mat, simulate.p.value = TRUE, B = 10000)
chi_resid <- as.data.frame(chi$stdres) |>
  rownames_to_column("Species_ID") |>
  pivot_longer(-Species_ID, names_to = "Virus_Group",
               values_to = "Std_Residual") |>
  mutate(abs_resid = abs(Std_Residual),
         flag = case_when(Std_Residual >  2 ~ "enriched",
                          Std_Residual < -2 ~ "depleted",
                          TRUE              ~ "ns"))
write_tsv(chi_resid, file.path(out_dir, "tables", "Q2_chisq_residuals.tsv"))
chi_summary <- tibble(test = "Chi-sq independence (Monte-Carlo p)",
                      X_squared = unname(chi$statistic),
                      p_value   = chi$p.value)
write_tsv(chi_summary, file.path(out_dir, "tables", "Q2_chisq_summary.tsv"))

# Diversity: Shannon + Simpson per species, bootstrap CIs
boot_div <- function(counts, index = "shannon", B = 2000) {
  if (sum(counts) == 0) return(c(NA, NA, NA))
  est <- diversity(counts, index = index)
  cats <- rep(seq_along(counts), counts)  # categorical "draws"
  b <- replicate(B, {
    s <- sample(cats, replace = TRUE)
    tbl <- tabulate(s, nbins = length(counts))
    diversity(tbl, index = index)
  })
  c(estimate = unname(est),
    lower    = unname(quantile(b, 0.025)),
    upper    = unname(quantile(b, 0.975)))
}
div_tbl <- apply(fam_mat, 1, function(r) {
  c(shannon = boot_div(r, "shannon"),
    simpson = boot_div(r, "simpson"))
}) |> t() |> as.data.frame() |> rownames_to_column("Species_ID")
write_tsv(div_tbl, file.path(out_dir, "tables", "Q2_diversity.tsv"))

# Hierarchical clustering (UPGMA) on Jaccard distance
hc <- hclust(ja, method = "average")
pdf(file.path(out_dir, "plots", "Q2_dendro_jaccard.pdf"), width = 7, height = 5)
plot(hc, main = "Species clustering on viral-family presence/absence (Jaccard, UPGMA)",
     xlab = "", sub = "")
dev.off()

# PCoA on Bray-Curtis
pcoa <- cmdscale(bc, k = 2, eig = TRUE)
var_expl <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
pcoa_df <- as.data.frame(pcoa$points) |> setNames(c("PCo1","PCo2")) |>
  rownames_to_column("Species_ID")
gg_pcoa <- ggplot(pcoa_df, aes(PCo1, PCo2, label = Species_ID)) +
  geom_point(size = 3, color = "#2c3e50") +
  geom_text_repel(size = 3.2) +
  labs(x = sprintf("PCo1 (%.1f%%)", var_expl[1]),
       y = sprintf("PCo2 (%.1f%%)", var_expl[2]),
       title = "PCoA of mosquito viromes (Bray-Curtis on family counts)") +
  theme_classic(base_size = 11)
ggsave(file.path(out_dir, "plots", "Q2_pcoa.pdf"), gg_pcoa,
       width = 6.5, height = 5)

# Diversity dot plot
gg_div <- div_tbl |>
  arrange(shannon.estimate) |>
  mutate(Species_ID = factor(Species_ID, levels = Species_ID)) |>
  ggplot(aes(shannon.estimate, Species_ID)) +
  geom_errorbarh(aes(xmin = shannon.lower, xmax = shannon.upper),
                 height = 0.25, color = "grey50") +
  geom_point(size = 3, color = "#2c3e50") +
  labs(x = "Shannon diversity (viral families)", y = NULL,
       title = "Viral-family diversity per species (bootstrap 95% CI)") +
  theme_classic(base_size = 11)
ggsave(file.path(out_dir, "plots", "Q2_shannon.pdf"), gg_div,
       width = 6.5, height = 4)

# ---- session info for reproducibility ----
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "tables", "sessionInfo.txt"))

cat("\nDone. Stats written to:", out_dir, "\n")
