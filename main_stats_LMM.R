# =============================================================================
# MEP amplitude ~ hemisphere x type x condition x muscle
# Linear mixed-effects model on the log scale, with post-hoc tests
# and model diagnostics.
#
# Project: TMS-Handedness
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Setup
# -----------------------------------------------------------------------------
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)      # adds Satterthwaite p-values to lmer objects
library(emmeans)       # estimated marginal means + contrasts
library(performance)   # check_model() and numeric diagnostics
library(see)           # plotting backend for performance
library(ggplot2)
library(patchwork)     # composing multi-panel figures
library(car)           # Levene's test

# ---- GLOBAL SWITCH ----------------------------------------------------------
# TRUE  -> every figure is written to figs/ (and also shown)
# FALSE -> figures are only displayed, nothing is written to disk
SAVE_FIGS <- TRUE

FIG_DIR <- "figs"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Small helper: saves only when SAVE_FIGS is TRUE, always prints the plot.
save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot,
           width = width, height = height, dpi = dpi)
    message("saved: ", file.path(FIG_DIR, name))
  }
  invisible(plot)
}

# Helper: emmeans names the CI columns lower.CL/upper.CL with finite df, but
# asymp.LCL/asymp.UCL when df are infinite -> normalise both cases.
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as.data.frame() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

theme_set(theme_classic(base_size = 6))

HEMI_COLS <- c(HD = "#2b6cb0", HE = "#c53030")

# Sum-to-zero (orthogonal) contrasts -> makes the Type III ANOVA interpretable.
# NOTE: this MUST be set BEFORE fitting the model.
options(contrasts = c("contr.sum", "contr.poly"))

# -----------------------------------------------------------------------------
# 1. Load and prepare the data
# -----------------------------------------------------------------------------
df_raw <- read_csv("data/results_reprocessed_all_trials.csv", show_col_types = FALSE)

df <- df_raw |>
  # the log transform requires strictly positive values
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    # MEP amplitudes are strongly right-skewed; log makes residuals ~normal
    # and turns multiplicative effects into additive ones
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    # LEVEL ORDER matters: the 1st level is the reference for the contrasts
    hemisphere = factor(hemisphere),                     # alphabetical: HD, HE
    type       = factor(type,      levels = c("R", "C")),
    condition  = factor(condition),
    muscle     = factor(muscle,    levels = c("FRC", "ECR", "FPB"))
  )

# Trial count
print(with(df, table(muscle, hemisphere, type)))   # look for empty cells

# -----------------------------------------------------------------------------
# 2. Fit the model
#
#   (1 + hemisphere | subject) = subject-specific intercept AND subject-specific
#   hemispheric effect, with the correlation between them estimated.
#   This is the correct random structure when each subject is measured on both
#   hemispheres: it prevents the hemisphere effect from being over-confident.
# -----------------------------------------------------------------------------
mod <- lmer(
  log_mep ~ hemisphere * type * condition * muscle + (1 + hemisphere | subject),
  data    = df,
  REML    = TRUE,                        # REML = unbiased variance components
  control = lmerControl(optimizer = "bobyqa",   # more stable than the default
                        optCtrl   = list(maxfun = 2e5))
)

# INTERPRETATION of summary():
#  - "Random effects": SD of the intercept = between-subject variability in
#    overall excitability; Corr near +/-1.00 signals a singular fit.
#  - "Fixed effects": with contr.sum the intercept is the grand mean of log_mep;
#    each coefficient is a deviation from that grand mean, not a level contrast.
summary(mod)

# INTERPRETATION of anova(type = 3):
#  - Only omnibus tests. A significant 3- or 4-way interaction means the
#    hemispheric asymmetry itself depends on the other factors, and only the
#    post-hoc contrasts (section 3) are directly interpretable.
anova(mod, type = 3)

# -----------------------------------------------------------------------------
# 3. Post-hoc: hemispheric effect within each muscle x type combination
# -----------------------------------------------------------------------------
emm <- emmeans(mod, ~ hemisphere | muscle * type, lmer.df = "satterthwaite")

con <- contrast(emm, method = "pairwise", adjust = "tukey") |>
  tidy_emm() |>
  # On the log scale a difference is a log-ratio, so exp() gives the
  # multiplicative effect: ratio = 1.30 -> 30% larger MEP amplitude.
  mutate(
    ratio    = exp(estimate),
    ratio_lo = exp(lower),
    ratio_hi = exp(upper)
  )

print(con[, c("contrast", "muscle", "type", "estimate", "ratio",
              "ratio_lo", "ratio_hi", "p.value")])

# Same thing done by emmeans itself: type = "response" back-transforms the
# contrasts and reports them as ratios with correct confidence intervals.
contrast(emm, "pairwise", adjust = "tukey", type = "response")

# -----------------------------------------------------------------------------
# 4. Figures
#
# Rationale: the finding is an INTERACTION (the sign of the HD-HE difference
# flips between R and C). Grouped bars force the reader to compare heights and
# hide the crossing, so we use:
#   4a. interaction plot (crossing lines) over per-subject means
#   4b. contrast plot (ratio vs 1.0) - matches exactly the reported test
#   4c. same interaction plot faceted by muscle, to show FPB specificity
# The y axis is log10 because the model is additive on the log scale:
# equal vertical distances then mean equal multiplicative effects.
# -----------------------------------------------------------------------------
emm_ht <- emmeans(mod, ~ hemisphere * type | muscle) |>
  tidy_emm() |>
  mutate(
    mep = exp(emmean),   # back-transform to mV (geometric mean)
    lo  = exp(lower),
    hi  = exp(upper)
  )

# Per-subject geometric means: the raw data behind the model estimates
d_subj <- df |>
  group_by(subject, muscle, hemisphere, type) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

DODGE <- position_dodge(width = 0.14)

# ---- 4a. Interaction plot, FPB only ----------------------------------------
d_fpb      <- filter(emm_ht, muscle == "FPB")
d_subj_fpb <- filter(d_subj, muscle == "FPB")

# p-values placed above the highest CI of each type
p_ann <- con |>
  filter(muscle == "FPB") |>
  mutate(label = sprintf("p = %.3f", p.value)) |>
  left_join(d_fpb |> group_by(type) |> summarise(ytop = max(hi), .groups = "drop"),
            by = "type")

p_int <- ggplot(d_fpb, aes(x = type, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  # background: each subject, thin lines connecting R -> C
  geom_line(data = d_subj_fpb,
            aes(group = interaction(subject, hemisphere)),
            alpha = 0.18, linewidth = 0.4) +
  geom_point(data = d_subj_fpb, alpha = 0.25, size = 1.2, position = DODGE) +
  # foreground: model-estimated marginal means with 95% CI.
  # These CIs already account for the random-effect structure (not raw SEM).
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 3, position = DODGE) +
  geom_text(data = p_ann, inherit.aes = FALSE,
            aes(x = type, y = ytop * 1.12, label = label), size = 3.2) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Type", y = "MEP amplitude (mV, log scale)",
       title = "FPB - reversal of hemispheric asymmetry",
       subtitle = "Model-estimated means (95% CI) over per-subject geometric means")

save_fig(p_int, "fpb_interaction.png", width = 5.5, height = 4.2)

# ---- 4b. Contrast plot: the effect itself ----------------------------------
# The finding is not "four means" but one ratio that changes sides.
# Points on opposite sides of 1.0, with CIs excluding it, ARE the interaction.
d_ratio <- filter(con, muscle == "FPB") |>
  mutate(label = sprintf("p = %.3f", p.value))

p_ratio <- ggplot(d_ratio, aes(x = ratio, y = type)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = ratio_lo, xmax = ratio_hi),
                 height = 0.12, linewidth = 0.7) +
  geom_point(size = 3.5) +
  geom_text(aes(label = label), vjust = -1.3, size = 3.2) +
  scale_x_log10() +
  labs(x = "MEP ratio, HD / HE (log scale)", y = "Type",
       title = "FPB - hemispheric asymmetry reverses between R and C",
       subtitle = "Ratio > 1 favours HD; dashed line = no asymmetry")

save_fig(p_ratio, "fpb_ratio.png", width = 5.5, height = 3.2)

# ---- 4c. Combined figure for the manuscript --------------------------------
p_combined <- (p_int / p_ratio) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(p_combined, "fpb_combined.png", width = 6, height = 7.5)

# ---- 4d. All muscles: shows the reversal is FPB-specific -------------------
p_all <- ggplot(emm_ht, aes(x = type, y = mep,
                            colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35) +
  geom_point(data = d_subj, alpha = 0.2, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  facet_wrap(~ muscle) +
  labs(x = "Type", y = "MEP amplitude (mV, log scale)",
       title = "Hemispheric asymmetry by muscle",
       subtitle = "Lines cross only in FPB -> the reversal is muscle-specific")

save_fig(p_all, "all_muscles_interaction.png", width = 9, height = 3.6)

# ---- 4e. Forest plot of all hemispheric contrasts --------------------------
# One-glance summary of every muscle x type comparison in the post-hoc table.
p_forest <- ggplot(con, aes(x = ratio, y = type, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = ratio_lo, xmax = ratio_hi),
                 height = 0.1, linewidth = 0.6,
                 position = position_dodge(0.5)) +
  geom_point(size = 2.8, position = position_dodge(0.5)) +
  scale_x_log10() +
  labs(x = "MEP ratio, HD / HE (log scale)", y = "Type",
       colour = "Muscle",
       title = "Hemispheric contrasts (Tukey-adjusted 95% CI)")

save_fig(p_forest, "contrasts_forest.png", width = 6, height = 3.4)

# -----------------------------------------------------------------------------
# 5. Graphical diagnostics
#
# check_model() panels and what to look for:
#  - Posterior predictive check : simulated vs observed density should overlap
#  - Linearity                  : flat, horizontal reference line
#  - Homogeneity of variance    : flat line, no funnel shape
#  - Influential observations   : points inside the Cook's distance contours
#  - Collinearity               : VIF < 5 (high VIF is EXPECTED and harmless
#                                 in a 4-way interaction model - ignore it)
#  - Normality of residuals     : points on the diagonal, tails may deviate
#  - Normality of random effects: subject intercepts/slopes on the diagonal
# -----------------------------------------------------------------------------
if (SAVE_FIGS) {
  # Panel by panel: avoids the "viewport too small" error from patchwork
  ck <- check_model(mod, panel = FALSE)
  for (nm in names(ck)) {
    ggsave(file.path(FIG_DIR, sprintf("check_%s.png", nm)),
           plot(ck[[nm]]), width = 7, height = 5, dpi = 150)
  }
  # Combined panel: needs a large device, hence units = "in"
  png(file.path(FIG_DIR, "check_model.png"),
      width = 14, height = 12, units = "in", res = 150)
  print(check_model(mod))
  dev.off()
  message("saved: model diagnostics in ", FIG_DIR)
} else {
  print(check_model(mod))
}

# -----------------------------------------------------------------------------
# 6. Numeric diagnostics
# -----------------------------------------------------------------------------
# p > .05 means the assumption is NOT rejected (i.e. the good outcome here).
# With large n these tests are over-powered: trust the plots more.
check_normality(mod)                        # residual normality
check_normality(mod, effects = "random")    # per-subject random effects
check_heteroscedasticity(mod)               # constant residual variance?
check_outliers(mod)                         # Cook's distance
r2(mod)                                     # marginal (fixed) vs conditional R2
model_performance(mod)                      # AIC, BIC, RMSE, ICC

# Levene's test per factor: unequal residual variance across groups.
# If a factor is significant, consider modelling the variance (nlme::weights)
# or reporting robust/heteroscedasticity-consistent inference.
res <- residuals(mod)
for (g in c("muscle", "hemisphere", "type", "condition")) {
  lv <- leveneTest(res ~ df[[g]])
  cat(sprintf("Levene %-11s F = %6.2f, p = %.4f\n",
              g, lv$`F value`[1], lv$`Pr(>F)`[1]))
}

# Residuals per subject: a subject with a mean far from 0 or a much larger SD
# is poorly fitted and may be driving the results.
df |>
  mutate(res = res) |>
  group_by(subject) |>
  summarise(mean = mean(res), sd = sd(res), n = n(), .groups = "drop") |>
  print(n = Inf)

# Extreme observations (|standardised residual| > 3): inspect these trials for
# measurement artefacts before deciding whether to exclude them.
df |>
  mutate(std_res = res / sd(res)) |>
  filter(abs(std_res) > 3) |>
  select(subject, muscle, hemisphere, type, MEP_amplitude, std_res) |>
  print(n = Inf)

# -----------------------------------------------------------------------------
# 7. Convergence and singularity
# -----------------------------------------------------------------------------
# Empty / NULL output = the optimiser converged cleanly.
cat("\n-- Convergence messages --\n")
print(mod@optinfo$conv$lme4$messages)
print(mod@optinfo$warnings)

# Rule of thumb: max|gradient| < 0.002 and min eigenvalue > 0 indicate a
# well-behaved optimum. A negative eigenvalue means the fit is not at a maximum.
cat("\n-- Optimiser derivatives --\n")
print(local({
  d <- mod@optinfo$derivs
  list(max_grad  = max(abs(d$gradient)),
       min_eigen = min(eigen(d$Hessian, only.values = TRUE)$values))
}))

# TRUE = singular fit: some variance is ~0 or a correlation is +/-1, meaning the
# random structure is too complex for the data. Fall back to mod_nocorr/mod_simple.
cat("\n-- Singularity --\n")
print(isSingular(mod, tol = 1e-4))   # lme4 native
print(check_singularity(mod))        # performance wrapper

# Inspect the variance components directly: look for SD = 0 or Corr = +/-1.00
cat("\n-- Variance components --\n")
print(VarCorr(mod))

# If convergence is doubtful, refit with every available optimiser: the fixed
# effects should be essentially identical across them.
# print(summary(allFit(mod)))

# -----------------------------------------------------------------------------
# 8. Comparing random-effect structures
#
# refit = FALSE keeps the REML fits, which is appropriate for a LRT on
# variance components (the fixed-effect part is identical in both models).
# -----------------------------------------------------------------------------
mod_nocorr <- lmer(   # random slope, but correlation fixed at 0
  log_mep ~ hemisphere * type * condition * muscle + (1 + hemisphere || subject),
  data = df, REML = TRUE, control = lmerControl(optimizer = "bobyqa")
)

mod_simple <- lmer(   # random intercept only
  log_mep ~ hemisphere * type * condition * muscle + (1 | subject),
  data = df, REML = TRUE, control = lmerControl(optimizer = "bobyqa")
)

# p < .05 -> the more complex structure is justified; keep the random slope.
# p > .05 -> prefer the simpler model (fewer parameters, no singularity risk).
anova(mod_simple, mod_nocorr, mod, refit = FALSE)

# Same conclusion from an information-criterion standpoint
compare_performance(mod_simple, mod_nocorr, mod, rank = TRUE)
