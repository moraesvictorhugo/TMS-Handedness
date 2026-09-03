# =============================================================================
# MODEL DIAGNOSTICS -- MEP amplitude ~ hemisphere x state x posture x muscle
#
# Companion to the inference script. Refits (or loads) the same model and runs
# graphical checks, numeric checks, convergence checks and an outlier
# sensitivity analysis. Produces NO result tables: nothing here should change
# the reported estimates, only the confidence with which they are reported.
#
# Project : TMS-Handedness
# n       : 9761 trials from 14 participants
#
# RUN ORDER: this script is standalone. It repeats the data preparation verbatim
# so that it can be run in a clean session; any change to the preparation in the
# inference script MUST be mirrored here or the two will silently diverge.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(performance)
library(see)            # plotting backend for performance
library(ggplot2)
library(patchwork)
library(car)            # Levene's test

SAVE_FIGS <- FALSE      # TRUE -> diagnostic panels written to figs_diag/
FIG_DIR   <- "figs_diag"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Refitting the 36-parameter random structure is slow. Cache it so that the
# diagnostics can be re-run without waiting, and so that the model checked here
# is byte-identical to the one reported.
MOD_CACHE <- "cache/mod_full.rds"
dir.create("cache", showWarnings = FALSE)

# contr.sum MUST match the inference script: with different coding the same
# model would produce different fixed-effect coefficients and different VIFs.
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

theme_set(theme_classic(base_size = 9))


# =============================================================================
# 1. DATA (identical to the inference script)
# =============================================================================

dat <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  rename(state = type, posture = condition) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    state      = factor(state, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

stopifnot(!any(is.na(dat$posture)))


# =============================================================================
# 2. MODEL
# =============================================================================

FORM <- log_mep ~ hemisphere * state * posture * muscle +
  (1 + hemisphere + state + muscle + posture | subject)

if (file.exists(MOD_CACHE)) {
  mod <- readRDS(MOD_CACHE)
  message("model loaded from cache: ", MOD_CACHE)
  # A cached model fitted on different data would invalidate every check below.
  stopifnot(nobs(mod) == nrow(dat))
} else {
  mod <- lmer(FORM, data = dat, REML = TRUE,
              control = lmerControl(optimizer = "bobyqa",
                                    optCtrl = list(maxfun = 2e5)))
  saveRDS(mod, MOD_CACHE)
  message("model fitted and cached: ", MOD_CACHE)
}

# Every section below indexes residuals against `dat` row-wise. lmer drops rows
# with missing predictors silently, so this must be verified, not assumed.
stopifnot(nobs(mod) == nrow(dat))

cat(sprintf("\nn = %d trials, %d subjects, %d fixed effects, %d random terms\n",
            nobs(mod), ngrps(mod), length(fixef(mod)),
            ncol(ranef(mod)$subject)))


# =============================================================================
# 3. GRAPHICAL DIAGNOSTICS
#
# What to look for in each panel:
#  - Linearity              : flat, horizontal reference line
#  - Homogeneity of variance: flat line, no funnel shape
#  - Normality of residuals : points on the diagonal; tails may deviate mildly
#  - Normality of random eff: subject intercepts/slopes on the diagonal
#  - Collinearity           : high VIF is EXPECTED and harmless in a 4-way
#                             interaction model with contr.sum -> ignore it
#  - Posterior predictive   : simulated vs observed densities should overlap
#
# The posterior predictive check and the influence panel simulate from the full
# model and are very slow at n = 9761, so the default call is restricted to the
# four assumption panels that reviewers actually request.
# =============================================================================

DIAG_CHECKS <- c("linearity", "homogeneity", "qq", "reqq")

if (SAVE_FIGS) {
  # Panel by panel: avoids the "viewport too small" error thrown by patchwork
  ck <- check_model(mod, check = DIAG_CHECKS, panel = FALSE)
  for (nm in names(ck)) {
    ggsave(file.path(FIG_DIR, sprintf("check_%s.png", nm)),
           plot(ck[[nm]]), width = 7, height = 5, dpi = 150)
  }
  # Combined panel: needs a large device, hence units = "in"
  png(file.path(FIG_DIR, "check_model.png"),
      width = 14, height = 10, units = "in", res = 150)
  print(check_model(mod, check = DIAG_CHECKS))
  dev.off()
  message("saved: model diagnostics in ", FIG_DIR)
} else {
  print(check_model(mod, check = DIAG_CHECKS))
}

# ---- Residuals vs fitted, split by cell ------------------------------------
# The pooled homogeneity panel above averages over all 36 design cells and can
# hide variance that differs BETWEEN cells. Since the whole analysis rests on
# cell-wise contrasts, inspect the cells directly: each facet should show an
# unstructured band of constant width around zero.
p_cell <- tibble(fit = fitted(mod),
                 res = resid(mod),
                 muscle = dat$muscle,
                 state  = dat$state) |>
  ggplot(aes(fit, res)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.10, size = 0.4) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "#c53030", linewidth = 0.5) +
  facet_grid(state ~ muscle) +
  labs(x = "fitted log(MEP)", y = "residual",
       title = "Residuals by muscle x state")

print(p_cell)
if (SAVE_FIGS) ggsave(file.path(FIG_DIR, "resid_by_cell.png"), p_cell,
                      width = 7, height = 5, dpi = 150)


# =============================================================================
# 4. NUMERIC DIAGNOSTICS
#
# For all of these, p > .05 means the assumption is NOT rejected (the desirable
# outcome). With n = 9761 these tests are heavily over-powered and will flag
# trivial deviations: trust the plots in section 3 over the p-values here.
# =============================================================================

cat("\n-- Assumption checks --\n")
print(check_normality(mod))                       # residual normality
print(check_normality(mod, effects = "random"))   # random-effect normality
print(check_heteroscedasticity(mod))              # constant residual variance

# check_outliers() on a merMod uses Cook's distance over ALL observations, which
# is dominated by n and rarely informative here; the standardised-residual list
# further down is the actionable version.
print(check_outliers(mod))

cat("\n-- Model performance --\n")
print(r2(mod))                  # marginal (fixed only) vs conditional R2
print(icc(mod))                 # proportion of variance attributable to subject
print(model_performance(mod))   # AIC, BIC, RMSE

# ---- Levene's test per factor ----------------------------------------------
# Detects unequal residual variance across the levels of each factor.
# If a factor is significant, consider modelling the variance explicitly
# (nlme::lme with weights = varIdent) or reporting robust inference.
# NOTE: at this n almost any factor will come out significant. Read the F ratio
# and the SD table below it, not the p-value.
res <- residuals(mod)

cat("\n-- Levene's test on model residuals --\n")
for (g in c("muscle", "hemisphere", "state", "posture")) {
  lv <- leveneTest(res ~ dat[[g]])
  cat(sprintf("  %-11s F = %6.2f, p = %.4f\n",
              g, lv$`F value`[1], lv$`Pr(>F)`[1]))
}

# Effect size for the tests above: how different are the SDs in practice?
# A ratio below ~1.5 between the largest and smallest is unproblematic for a
# balanced design, whatever Levene says.
cat("\n-- Residual SD per factor level --\n")
for (g in c("muscle", "hemisphere", "state", "posture")) {
  s <- tapply(res, dat[[g]], sd)
  cat(sprintf("  %-11s %s  | max/min = %.2f\n",
              g, paste(sprintf("%s=%.3f", names(s), s), collapse = "  "),
              max(s) / min(s)))
}

# ---- Residuals per subject -------------------------------------------------
# A subject whose mean residual is far from 0, or whose SD is much larger than
# the others, is poorly fitted and may be driving the group-level result.
# With only 14 subjects, one aberrant participant matters.
cat("\n-- Residual summary per subject --\n")
dat |>
  mutate(.res = res) |>
  group_by(subject) |>
  summarise(mean = mean(.res), sd = sd(.res), n = n(), .groups = "drop") |>
  arrange(desc(abs(mean))) |>
  print(n = Inf)

# ---- Extreme observations --------------------------------------------------
# |standardised residual| > 3. Inspect these trials for measurement artefacts
# (stimulation artefact, background EMG, coil displacement) BEFORE deciding
# whether to exclude them; do not exclude on statistical grounds alone.
cat("\n-- Trials with |standardised residual| > 3 --\n")
out_tbl <- dat |>
  mutate(.std_res = res / sd(res)) |>
  filter(abs(.std_res) > 3) |>
  select(subject, muscle, hemisphere, state, posture,
         MEP_amplitude, .std_res) |>
  arrange(desc(abs(.std_res)))

print(out_tbl, n = Inf)
cat(sprintf("  %d of %d trials (%.2f%%); ~%.1f expected under normality\n",
            nrow(out_tbl), nrow(dat), 100 * nrow(out_tbl) / nrow(dat),
            0.0027 * nrow(dat)))

# Concentration matters more than count: if the extremes cluster in one subject
# or one cell, they are a data-quality problem, not a distributional tail.
if (nrow(out_tbl) > 0) {
  cat("\n  by subject:\n"); print(table(out_tbl$subject))
  cat("\n  by cell:\n");    print(with(out_tbl, table(muscle, state)))
}


# =============================================================================
# 5. CONVERGENCE AND SINGULARITY
# =============================================================================

# Empty / NULL output = the optimiser converged cleanly.
cat("\n-- Convergence messages --\n")
print(mod@optinfo$conv$lme4$messages)
print(mod@optinfo$warnings)

# Rule of thumb: max|gradient| < 0.002 and min eigenvalue > 0 indicate a
# well-behaved optimum. A negative eigenvalue means the fit is NOT at a maximum.
cat("\n-- Optimiser derivatives --\n")
print(local({
  d <- mod@optinfo$derivs
  list(max_grad  = max(abs(d$gradient)),
       min_eigen = min(eigen(d$Hessian, only.values = TRUE)$values))
}))

# TRUE = singular fit: some variance component is ~0 or a correlation is +/-1,
# meaning the random structure is too complex for the available data.
# Remedy: drop the correlations, (1 + hemisphere || subject), or the slope.
cat("\n-- Singularity --\n")
print(isSingular(mod, tol = 1e-4))   # lme4 native
print(check_singularity(mod))        # performance wrapper

# Inspect the variance components directly: look for SD = 0 or Corr = +/-1.00
cat("\n-- Variance components --\n")
print(VarCorr(mod))

# Explicit scan of the correlation matrix: 8 random terms give 28 correlations,
# too many to eyeball reliably in the printed triangle above.
cat("\n-- Random-effect correlations with |r| > 0.9 --\n")
print(local({
  cm <- attr(VarCorr(mod)$subject, "correlation")
  ut <- which(upper.tri(cm) & abs(cm) > 0.9, arr.ind = TRUE)
  if (nrow(ut) == 0) "none -- random structure is identified" else
    tibble(term1 = rownames(cm)[ut[, 1]],
           term2 = colnames(cm)[ut[, 2]],
           r     = cm[ut])
}))


# =============================================================================
# 6. SENSITIVITY: does the conclusion survive without the extreme trials?
#
# This is the check that decides whether the outliers listed in section 4 need
# to be discussed in the paper. The full model is refitted after dropping
# |std. residual| > 3 and the two headline contrasts are compared.
#
# INTERPRETATION: if the ratios move by less than ~5%, the extremes are
# irrelevant and one sentence in the Methods suffices. If any contrast changes
# sign or loses significance, the outliers must be reported and justified.
#
# The refit is NOT the reported model -- excluding data on statistical grounds
# alone is not defensible. It exists only to bound the influence of the tails.
# =============================================================================

RUN_SENSITIVITY <- TRUE   # FALSE to skip the second fit

if (RUN_SENSITIVITY) {
  library(emmeans)
  emm_options(lmerTest.limit = 0, pbkrtest.limit = 0)   # match inference script

  dat_trim <- dat |> filter(abs(res / sd(res)) <= 3)
  cat(sprintf("\n-- Sensitivity refit: %d -> %d trials --\n",
              nrow(dat), nrow(dat_trim)))

  mod_trim <- lmer(FORM, data = dat_trim, REML = TRUE,
                   control = lmerControl(optimizer = "bobyqa",
                                         optCtrl = list(maxfun = 2e5)))

  # Helper: the hemisphere x state interaction per muscle, on the ratio scale.
  # This is the fragile confirmatory result (SE ~ 0.13, df = 13), so it is the
  # one worth stress-testing.
  hsm_rr <- function(m, tag) {
    contrast(emmeans(m, ~ hemisphere * state | muscle),
             interaction = c("pairwise", "revpairwise"), adjust = "none") |>
      summary(infer = TRUE) |>
      as_tibble() |>
      transmute(muscle, model = tag,
                rr = exp(estimate), p = p.value)
  }

  cat("\n-- hemisphere x state interaction: full vs trimmed --\n")
  print(bind_rows(hsm_rr(mod, "full"), hsm_rr(mod_trim, "trimmed")) |>
          arrange(muscle, model), n = Inf)

  # And the strongest posture result, which should be immovable.
  spm_rr <- function(m, tag) {
    contrast(emmeans(m, ~ state * posture | muscle),
             interaction = c("revpairwise", "revpairwise"), adjust = "none") |>
      summary(infer = TRUE) |>
      as_tibble() |>
      filter(muscle == "FPB", posture_revpairwise == "P45 - N45") |>
      transmute(model = tag, rr = exp(estimate), p = p.value)
  }

  cat("\n-- FPB state x posture (P45 - N45): full vs trimmed --\n")
  print(bind_rows(spm_rr(mod, "full"), spm_rr(mod_trim, "trimmed")))

  cat("\n-- Fixed-effect agreement --\n")
  cat(sprintf("  max |change| in fixef: %.4f  (log scale)\n",
              max(abs(fixef(mod) - fixef(mod_trim)))))
}


# =============================================================================
# 7. RANDOM STRUCTURE JUSTIFICATION
#
# A reviewer will ask why 36 covariance parameters were estimated from 14
# subjects. This compares the reported model against the parsimonious fallback.
# REML criteria are NOT comparable across different FIXED effects, but the fixed
# structure is identical here, so the LRT is valid.
#
# If the richer model does not win, report the simpler one: it will give wider,
# more honest intervals for the hemisphere contrasts.
# =============================================================================

RUN_MODEL_COMPARISON <- TRUE

if (RUN_MODEL_COMPARISON) {
  mod_simple <- lmer(
    log_mep ~ hemisphere * state * posture * muscle + (1 + hemisphere | subject),
    data = dat, REML = TRUE,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

  cat("\n-- Random structure comparison (refit with ML) --\n")
  print(anova(mod_simple, mod))

  # The practical question is not fit but precision: does the extra structure
  # change the SE of the effect that matters?
  cat("\n-- SE of the hemisphere main effect --\n")
  cat(sprintf("  simple : %.4f\n  full   : %.4f\n",
              sqrt(vcov(mod_simple)["hemisphere1", "hemisphere1"]),
              sqrt(vcov(mod)["hemisphere1", "hemisphere1"])))
}