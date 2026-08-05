# =============================================================================
# MEP amplitude ~ hemisphere x state x posture x muscle
#
# Linear mixed-effects model fitted on the log scale, with planned post-hoc
# contrasts and full model diagnostics. Figures are produced by a separate
# script.
#
# Project : TMS-Handedness
# Response: log(MEP amplitude)
# Design  : 2 (hemisphere) x 2 (state) x 3 (posture) x 3 (muscle), all within-subject
# n       : 9780 trials from 14 participants
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

library(readr)
library(dplyr)
library(tibble)        # as_tibble() -> enables print(n = Inf) on contrast tables
library(lme4)
library(lmerTest)      # adds Satterthwaite p-values to lmer objects
library(emmeans)       # estimated marginal means + contrasts
library(performance)   # check_model() and numeric diagnostics
library(see)           # plotting backend for performance
library(car)           # Levene's test


# ---- Global switches --------------------------------------------------------
# FULL_DF    TRUE  -> force Satterthwaite df despite n > 3000 (slow, memory-heavy)
#            FALSE -> accept asymptotic z-tests (report z, not t, in the paper)
FULL_DF <- FALSE

# ---- emmeans degrees-of-freedom policy --------------------------------------
# With n = 9780 (> 3000) emmeans prints a Note and falls back to asymptotic (z)
# tests, reporting "Degrees-of-freedom method: asymptotic". Passing
# lmer.df = "satterthwaite" in that situation has NO effect, so the choice is
# made explicit here ONCE and never overridden further down. Do not call
# emm_options() again below: doing so would silently give different sections
# different df methods.
#
# CONSEQUENCE OF FULL_DF = FALSE: all contrast statistics are z, and the
# confidence intervals are marginally narrower than their finite-df equivalents.
# The manuscript must report z and state why df are unavailable.
if (FULL_DF) {
  emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000)
  message("emmeans: Satterthwaite df enabled (expect long runtime).")
} else {
  message("emmeans: asymptotic (z) tests will be used -> report z, not t.")
}

# ---- Contrast coding -------------------------------------------------------
# Sum-to-zero (orthogonal) contrasts make the Type III ANOVA interpretable:
# each main effect is tested averaged over the other factors.
# MUST be set BEFORE fitting the model.
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)   # force decimal notation in printed p-values

# ---- Helpers ---------------------------------------------------------------

# emmeans names the CI columns lower.CL/upper.CL with finite df, but
# asymp.LCL/asymp.UCL when df are infinite -> normalise both cases.
# Returns a tibble so that print(n = Inf) works downstream.
# NOTE: summary(infer = TRUE) is called here, so passing infer = c(TRUE, TRUE)
# to contrast() is redundant and is omitted everywhere below.
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

# Back-transforms a log-scale contrast into a multiplicative ratio with CI.
# ratio = 1.30 -> the numerator level is 30% larger than the denominator.
add_ratio <- function(x) {
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

# =============================================================================
# 1. LOAD AND PREPARE THE DATA
# =============================================================================

dat_raw <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                    show_col_types = FALSE)

# NOTE: the object is named `dat`, not `df`, to avoid masking stats::df().
dat <- dat_raw |>
  # the log transform requires strictly positive values
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  # rename to substantive labels: type -> state, condition -> posture
  rename(state = type, posture = condition) |>
  mutate(
    # MEP amplitudes are strongly right-skewed; the log makes residuals ~normal
    # and turns multiplicative effects into additive ones
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    # LEVEL ORDER matters: it defines the direction of every contrast below.
    # posture is ordered N45 < 0 < P45 so that revpairwise yields the
    # anatomically intuitive comparisons (0 - N45, P45 - N45, P45 - 0) rather
    # than whatever alphabetical order happens to produce.
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    state      = factor(state, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

# Guard against a silent typo in the posture level names above.
stopifnot(!any(is.na(dat$posture)))

# Design check: look for empty or badly unbalanced cells before fitting.
cat("\n-- Trial counts per cell --\n")
print(with(dat, table(muscle, hemisphere, state)))
print(with(dat, table(muscle, posture, state)))

cat(sprintf("\nn = %d trials from %d participants\n",
            nrow(dat), dplyr::n_distinct(dat$subject)))

# =============================================================================
# 2. FIT THE MODEL
#
# Random structure: (1 + hemisphere * state + muscle + posture | subject)
#   - subject-specific intercept = between-subject differences in overall
#     corticospinal excitability
#   - subject-specific hemisphere, state, muscle and posture slopes, plus the
#     hemisphere:state interaction, all with freely estimated correlations
#
# WARNING: this structure estimates 8 random-effect terms from 14 participants,
# i.e. a 8x8 covariance matrix with 36 free parameters. It is very likely to be
# singular or to yield unstable correlations. Section 7 MUST be inspected before
# any inference is trusted: if isSingular(mod) is TRUE, or if any random-effect
# correlation is at +/-1.00, refit with the parsimonious structure below and
# report THAT model.
#
#   mod <- lmer(
#     log_mep ~ hemisphere * state * posture * muscle + (1 + hemisphere | subject),
#     data = dat, REML = TRUE,
#     control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
#   )
#
# The fallback keeps only the subject-specific hemisphere slope, which is the
# minimum needed to stop the hemisphere effect from being over-confident when
# every subject is measured on both hemispheres.
# =============================================================================

mod <- lmer(
  log_mep ~ hemisphere * state * posture * muscle +
    (1 + hemisphere * state + muscle + posture | subject),
  data    = dat,
  REML    = TRUE,                                # unbiased variance components
  control = lmerControl(optimizer = "bobyqa",    # more stable than the default
                        optCtrl   = list(maxfun = 2e5))
)

# Fail loudly rather than reporting a degenerate fit by accident.
if (isSingular(mod)) {
  warning("SINGULAR FIT: the random structure is too rich for 14 subjects. ",
          "Refit with (1 + hemisphere | subject) before reporting anything.",
          call. = FALSE)
}

# How to read summary():
#  - "Random effects": SD of the intercept = between-subject excitability spread;
#    a correlation near +/-1.00 signals a singular fit (see section 7).
#  - "Fixed effects" : with contr.sum the intercept is the grand mean of log_mep
#    and each coefficient is a deviation from it, NOT a level-vs-level contrast.
#    Do not interpret these coefficients directly; use the contrasts in section 3.
summary(mod)

# How to read anova(type = 3):
#  - These are omnibus tests only. A significant 3- or 4-way interaction means
#    the lower-order effects are conditional and cannot stand alone.
#  - Only the post-hoc contrasts (section 3) are directly interpretable.
#
# MIXED TEST STATISTICS: lmerTest::anova() computes Satterthwaite df and reports
# F tests, because lmerTest.limit governs emmeans ONLY and does not apply here.
# With FULL_DF = FALSE the omnibus table therefore shows F while every contrast
# below shows z. This is expected, not an error, but it must be stated in the
# Methods so that reviewers are not surprised by the mismatch.
cat("\n-- Type III ANOVA (Satterthwaite) --\n")
print(anova(mod, type = 3))

# =============================================================================
# 3a. POST-HOC: hemisphere x state x muscle
#
# CONFIRMATORY TARGET: whether the right/left asymmetry DIFFERS between rest
# and contraction, separately for each muscle (int_hsm, below). The family for
# that question is the 3 muscles, so Holm is applied across muscles.
#
# The 6 cell-wise contrasts (con_hsm) describe the direction and magnitude of
# the asymmetry within each cell. Hemisphere has only 2 levels, so there is
# exactly ONE contrast per cell and no within-cell adjustment applies; they are
# reported unadjusted, alongside a Holm column computed over the 6-test family.
#
# CIs in both tables are UNADJUSTED while p-values are Holm-corrected. This is
# conventional but must be declared, since a CI can exclude 1.0 while the
# corrected p-value exceeds 0.05.
# =============================================================================

emm_hsm <- emmeans(mod, ~ hemisphere | muscle * state)

# The contrast is defined by an explicit vector rather than "pairwise" so that
# the direction stays right - left even if the factor levels are reordered.
con_hsm <- contrast(emm_hsm,
                    method = list("right - left" = c(1, -1)),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

cat("\n-- Hemispheric contrasts (right - left), averaged over posture --\n")
cat("   CIs unadjusted; p_holm corrected across the 6 contrasts.\n")
print(con_hsm |>
        select(contrast, muscle, state, estimate,
               ratio, ratio_lo, ratio_hi, p.value, p_holm),
      n = Inf)

# ---- The interaction itself -------------------------------------------------
# Comparing two p-values across cells is NOT a test of the interaction.
# This tests whether the right-left ratio DIFFERS between rest and contraction,
# separately for each muscle. Holm is applied manually because `| muscle` would
# otherwise create three families of size one, for which any built-in
# adjustment is the identity.
int_hsm <- contrast(emmeans(mod, ~ hemisphere * state | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  mutate(p_holm          = p.adjust(p.value, method = "holm"),
         ratio_of_ratios = exp(estimate),
         rr_lo           = exp(lower),
         rr_hi           = exp(upper))

cat("\n-- Interaction contrasts: does the asymmetry change with state? --\n")
print(int_hsm, n = Inf)


# =============================================================================
# 3b. POST-HOC: state x posture x muscle
#
# This interaction does NOT involve hemisphere. The contrast of interest here
# is BETWEEN POSTURES, within each state x muscle cell, averaged over
# hemisphere. On the log scale each difference is a multiplicative ratio
# between two postures (e.g. P45 / N45).
#
# Posture has 3 levels, so the three pairwise comparisons form a complete
# pairwise family within each cell. However, emmeans' own `adjust` would treat
# each `by` group as its OWN family (6 families of 3 tests), which is far looser
# than the label "holm" implies. Holm is therefore applied manually across all
# 18 contrasts.
#
# REDUNDANCY: the three pairwise contrasts per cell are linearly dependent
# (P45 - N45 equals the sum of the other two), so the 18-test family carries
# less independent information than its size suggests and Holm is conservative
# here. Reporting only P45 - N45 (6 tests) would be a defensible, better-powered
# alternative if the manuscript needs it.
# =============================================================================

emm_spm <- emmeans(mod, ~ posture | state * muscle)

con_spm <- contrast(emm_spm, method = "revpairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

cat("\n-- Posture contrasts, within each state x muscle cell --\n")
cat("   CIs unadjusted; p_holm corrected across all 18 contrasts.\n")
print(con_spm |>
        select(contrast, state, muscle, estimate,
               ratio, ratio_lo, ratio_hi, p.value, p_holm),
      n = Inf)

# ---- The interaction itself -------------------------------------------------
# Tests whether the state effect (contraction - rest) differs BETWEEN postures,
# per muscle: a ratio of ratios on the log scale, where 1.00 means the state
# effect is identical in the two postures. Holm across the 9 contrasts.
int_spm <- contrast(emmeans(mod, ~ state * posture | muscle),
                    interaction = c("revpairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  mutate(p_holm          = p.adjust(p.value, method = "holm"),
         ratio_of_ratios = exp(estimate),
         rr_lo           = exp(lower),
         rr_hi           = exp(upper))

cat("\n-- Interaction contrasts: does the state effect differ across postures? --\n")
print(int_spm |>
        select(muscle, state_revpairwise, posture_revpairwise,
               estimate, SE, z.ratio, ratio_of_ratios, rr_lo, rr_hi,
               p.value, p_holm),
      n = Inf)

# ---- Holm family sizes, for the Methods section -----------------------------
cat("\n-- Holm family sizes (report in Methods) --\n")
cat("  3a simple  (hemisphere) :", nrow(con_hsm), "\n")
cat("  3a interaction          :", nrow(int_hsm), "\n")
cat("  3b simple  (posture)    :", nrow(con_spm), "\n")
cat("  3b interaction          :", nrow(int_spm), "\n")
cat("  Tukey not applicable to hemisphere: only 2 levels.\n\n")

# =============================================================================
# 5. GRAPHICAL DIAGNOSTICS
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
# model and are very slow at n = 9780, so the default call is restricted to the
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


# =============================================================================
# 6. NUMERIC DIAGNOSTICS
#
# For all of these, p > .05 means the assumption is NOT rejected (the desirable
# outcome). With n = 9780 these tests are heavily over-powered and will flag
# trivial deviations: trust the plots in section 5 over the p-values here.
# =============================================================================

cat("\n-- Assumption checks --\n")
print(check_normality(mod))                       # residual normality
print(check_normality(mod, effects = "random"))   # random-effect normality
print(check_heteroscedasticity(mod))              # constant residual variance
print(check_outliers(mod))                        # Cook's distance

cat("\n-- Model performance --\n")
print(r2(mod))                  # marginal (fixed only) vs conditional R2
print(model_performance(mod))   # AIC, BIC, RMSE, ICC


# ---- Levene's test per factor ----------------------------------------------
# Detects unequal residual variance across the levels of each factor.
# If a factor is significant, consider modelling the variance explicitly
# (nlme::lme with weights = varIdent) or reporting robust inference.
res <- residuals(mod)

cat("\n-- Levene's test on model residuals --\n")
for (g in c("muscle", "hemisphere", "state", "posture")) {
  lv <- leveneTest(res ~ dat[[g]])
  cat(sprintf("  %-11s F = %6.2f, p = %.4f\n",
              g, lv$`F value`[1], lv$`Pr(>F)`[1]))
}

# ---- Residuals per subject -------------------------------------------------
# A subject whose mean residual is far from 0, or whose SD is much larger than
# the others, is poorly fitted and may be driving the group-level result.
cat("\n-- Residual summary per subject --\n")
dat |>
  mutate(res = res) |>
  group_by(subject) |>
  summarise(mean = mean(res), sd = sd(res), n = n(), .groups = "drop") |>
  print(n = Inf)


# ---- Extreme observations --------------------------------------------------
# |standardised residual| > 3. Inspect these trials for measurement artefacts
# (stimulation artefact, background EMG, coil displacement) BEFORE deciding
# whether to exclude them; do not exclude on statistical grounds alone.
cat("\n-- Trials with |standardised residual| > 3 --\n")
dat |>
  mutate(std_res = res / sd(res)) |>
  filter(abs(std_res) > 3) |>
  select(subject, muscle, hemisphere, state, posture,
         MEP_amplitude, std_res) |>
  arrange(desc(abs(std_res))) |>
  print(n = Inf)


# =============================================================================
# 7. CONVERGENCE AND SINGULARITY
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
# Remedy: drop the correlation, (1 + hemisphere || subject), or the random slope.
cat("\n-- Singularity --\n")
print(isSingular(mod, tol = 1e-4))   # lme4 native
print(check_singularity(mod))        # performance wrapper

# Inspect the variance components directly: look for SD = 0 or Corr = +/-1.00
cat("\n-- Variance components --\n")
print(VarCorr(mod))

# If convergence is doubtful, refit with every available optimiser: the fixed
# effects should be essentially identical across all of them.
# print(summary(allFit(mod)))