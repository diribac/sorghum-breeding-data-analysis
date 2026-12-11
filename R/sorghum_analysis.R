# =============================================================================
# Sorghum multi-environment trial analysis in R
# -----------------------------------------------------------------------------
# Design : 20 genotypes x 3 locations x 3 reps, RCBD within each location
# Steps  : 1. import & check data   2. descriptive statistics
#          3. ANOVA (per location and combined)
#          4. variance components & broad-sense heritability
#          5. trait correlations     6. figures
# Data   : data/sorghum_met_trial.csv (SIMULATED, for teaching only)
#
# Run from the project folder:   Rscript R/sorghum_analysis.R
# Packages: ggplot2 (required), lme4 (optional, used to double-check step 4)
# =============================================================================

library(ggplot2)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

traits <- c("grain_yield_t_ha", "days_to_flowering", "plant_height_cm",
            "anthracnose_1to9", "grain_mold_1to9", "kernel_wt_1000_g")

# -----------------------------------------------------------------------------
# 1. Import and check the data
# -----------------------------------------------------------------------------
dat <- read.csv("data/sorghum_met_trial.csv")

# Design columns must be factors (categories), not numbers.
# If 'rep' stays numeric, R fits it as a slope instead of a block effect.
dat$location <- factor(dat$location)
dat$rep      <- factor(dat$rep)
dat$genotype <- factor(dat$genotype)

str(dat)
cat("\nMissing values per column:\n");  print(colSums(is.na(dat)))
cat("\nPlots per genotype x location (should all be 3):\n")
print(table(dat$genotype, dat$location)[1:5, ])   # first 5 rows as a check

# Simple range checks: disease scores must be on the 1-9 scale
stopifnot(all(dat$anthracnose_1to9 %in% 1:9), all(dat$grain_mold_1to9 %in% 1:9))

# -----------------------------------------------------------------------------
# 2. Descriptive statistics
# -----------------------------------------------------------------------------
describe <- function(x) c(mean = mean(x), sd = sd(x), min = min(x), max = max(x),
                          CV_percent = 100 * sd(x) / mean(x))
desc <- t(sapply(dat[traits], describe))
cat("\nDescriptive statistics (all plots):\n"); print(round(desc, 2))
write.csv(round(desc, 3), "results/R_descriptive_stats.csv")

# Location means for grain yield
cat("\nGrain yield mean by location:\n")
print(round(tapply(dat$grain_yield_t_ha, dat$location, mean), 2))

# Genotype means across all locations (the values a breeder ranks on)
geno_means <- aggregate(dat[traits], by = list(genotype = dat$genotype), FUN = mean)
geno_means <- geno_means[order(-geno_means$grain_yield_t_ha), ]
cat("\nTop 5 genotypes for grain yield:\n")
print(head(geno_means[, c("genotype", "grain_yield_t_ha", "anthracnose_1to9")], 5),
      row.names = FALSE, digits = 3)
write.csv(geno_means, "results/R_genotype_means.csv", row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Analysis of variance
# -----------------------------------------------------------------------------
# 3a. Per location (RCBD): y = rep + genotype + error
cat("\n--- RCBD ANOVA for grain yield at each location ---\n")
for (loc in levels(dat$location)) {
  cat("\n", loc, "\n")
  print(anova(lm(grain_yield_t_ha ~ rep + genotype, data = subset(dat, location == loc))))
}

# 3b. Combined over locations:
#     y = location + rep(location) + genotype + genotype:location + error
# With locations treated as random, the F-tests in the lm() table are not all
# correct, so we build the correct ones from the mean squares ourselves.
combined_anova <- function(trait) {
  f   <- as.formula(paste(trait, "~ location + location:rep + genotype + genotype:location"))
  tab <- anova(lm(f, data = dat))
  ms  <- setNames(tab[["Mean Sq"]], rownames(tab))
  df  <- setNames(tab[["Df"]],      rownames(tab))
  # Correct tests: location vs rep(location), genotype vs G x L
  # (G x L and rep(location) are tested against the residual, as lm() already does)
  test <- function(tab, term, error_term) {
    tab[term, "F value"] <- ms[term] / ms[error_term]
    tab[term, "Pr(>F)"]  <- pf(tab[term, "F value"], df[term], df[error_term], lower.tail = FALSE)
    tab
  }
  tab <- test(tab, "location", "location:rep")
  tab <- test(tab, "genotype", "location:genotype")
  tab
}
cat("\n--- Combined ANOVA for grain yield (correct F-tests) ---\n")
print(combined_anova("grain_yield_t_ha"))

# -----------------------------------------------------------------------------
# 4. Variance components and broad-sense heritability (entry-mean basis)
# -----------------------------------------------------------------------------
# Expected mean squares for a balanced RCBD across e locations with r reps:
#   MS_G   = s2_e + r*s2_ge + r*e*s2_g
#   MS_GxL = s2_e + r*s2_ge
#   MS_err = s2_e
# H2 = s2_g / (s2_g + s2_ge/e + s2_e/(r*e))
e <- nlevels(dat$location)
r <- nlevels(dat$rep)

heritability <- function(trait) {
  tab <- anova(lm(as.formula(paste(trait, "~ location + location:rep + genotype + genotype:location")),
                  data = dat))
  ms   <- setNames(tab[["Mean Sq"]], rownames(tab))
  s2_e  <- ms["Residuals"]
  s2_ge <- max((ms["location:genotype"] - s2_e) / r, 0)
  s2_g  <- max((ms["genotype"] - ms["location:genotype"]) / (r * e), 0)
  H2    <- s2_g / (s2_g + s2_ge / e + s2_e / (r * e))
  c(var_G = unname(s2_g), var_GxL = unname(s2_ge), var_error = unname(s2_e),
    H2 = unname(H2), GCV_percent = unname(100 * sqrt(s2_g) / mean(dat[[trait]])))
}
h2 <- t(sapply(traits, heritability))
cat("\nVariance components and heritability:\n"); print(round(h2, 3))
write.csv(round(h2, 4), "results/R_heritability.csv")

# Optional cross-check with a mixed model (same answer for balanced data)
if (requireNamespace("lme4", quietly = TRUE)) {
  m  <- lme4::lmer(grain_yield_t_ha ~ location + (1 | location:rep) + (1 | genotype) +
                     (1 | genotype:location), data = dat)
  vc <- as.data.frame(lme4::VarCorr(m))
  cat("\nlme4 check, grain yield variance components:\n"); print(vc[, c("grp", "vcov")], digits = 3)
}

# -----------------------------------------------------------------------------
# 5. Trait correlations (on genotype means)
# -----------------------------------------------------------------------------
gm <- geno_means[traits]
cor_mat <- cor(gm)
p_mat   <- outer(seq_along(traits), seq_along(traits),
                 Vectorize(function(i, j) cor.test(gm[[i]], gm[[j]])$p.value))
dimnames(p_mat) <- dimnames(cor_mat)
cat("\nPhenotypic correlations among genotype means:\n"); print(round(cor_mat, 2))
write.csv(round(cor_mat, 3), "results/R_correlations.csv")
write.csv(signif(p_mat, 3), "results/R_correlation_pvalues.csv")

# -----------------------------------------------------------------------------
# 6. Figures
# -----------------------------------------------------------------------------
theme_set(theme_bw(base_size = 12))

# 6a. Yield distribution by location
p1 <- ggplot(dat, aes(location, grain_yield_t_ha, fill = location)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  labs(x = NULL, y = "Grain yield (t/ha)", title = "Grain yield by location") +
  theme(legend.position = "none")
ggsave("figures/R_yield_by_location.png", p1, width = 6, height = 4.5, dpi = 150)

# 6b. G x E interaction plot: crossing lines mean genotype ranks change
gxl <- aggregate(grain_yield_t_ha ~ genotype + location, data = dat, FUN = mean)
top <- head(as.character(geno_means$genotype), 5)
gxl$group <- ifelse(gxl$genotype %in% top, as.character(gxl$genotype), "Other")
p2 <- ggplot(gxl, aes(location, grain_yield_t_ha, group = genotype, colour = group)) +
  geom_line(linewidth = 0.8) + geom_point() +
  scale_colour_manual(values = c(setNames(scales::hue_pal()(5), top), Other = "grey75"),
                      breaks = top) +
  labs(x = NULL, y = "Mean grain yield (t/ha)", colour = "Top 5",
       title = "Genotype x location interaction")
ggsave("figures/R_gxe_interaction.png", p2, width = 7, height = 4.5, dpi = 150)

# 6c. Correlation heatmap
cl <- as.data.frame(as.table(cor_mat))
p3 <- ggplot(cl, aes(Var1, Var2, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", Freq)), size = 3.5) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       limits = c(-1, 1), name = "r") +
  labs(x = NULL, y = NULL, title = "Correlations among genotype means") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave("figures/R_correlation_heatmap.png", p3, width = 7, height = 6, dpi = 150)

# 6d. Yield vs anthracnose: the trade-off breeders select against
p4 <- ggplot(geno_means, aes(anthracnose_1to9, grain_yield_t_ha)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey40") +
  geom_point(size = 2.5, colour = "#2166AC") +
  geom_text(aes(label = genotype), vjust = -0.8, size = 3) +
  labs(x = "Anthracnose severity (1 = resistant, 9 = susceptible)",
       y = "Mean grain yield (t/ha)", title = "Yield vs anthracnose (genotype means)")
ggsave("figures/R_yield_vs_anthracnose.png", p4, width = 6.5, height = 4.5, dpi = 150)

cat("\nDone. Tables are in results/ and figures are in figures/.\n")
