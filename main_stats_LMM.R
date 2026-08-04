# =============================================================================
# MEP amplitude ~ hemisphere x state x posture x muscle
#
# Linear mixed-effects model fitted on the log scale, with post-hoc contrasts,
# interaction figures, and full model diagnostics.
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
library(ggplot2)
library(patchwork)     # composing multi-panel figures
library(car)           # Levene's test


# ---- Global switches --------------------------------------------------------
# SAVE_FIGS  TRUE  -> every figure is written to figs/ (and also displayed)
#            FALSE -> figures are only displayed, nothing is written to disk
# FULL_DF    TRUE  -> force Satterthwaite df despite n > 3000 (slow, memory-heavy)
#            FALSE -> accept asymptotic z-tests (report z, not t, in the paper)
SAVE_FIGS <- FALSE
FULL_DF   <- FALSE

FIG_DIR <- "figs"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- emmeans degrees-of-freedom policy --------------------------------------
# With n = 9780 (> 3000) emmeans SILENTLY disables Satterthwaite and falls back
# to asymptotic (z) tests, printing "Degrees-of-freedom method: asymptotic".
# Passing lmer.df = "satterthwaite" in that situation has NO effect, so the
# choice is made explicit here once and never repeated in the calls below.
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

# ---- Plot defaults ---------------------------------------------------------
theme_set(theme_classic(base_size = 9))

HEMI_COLS   <- c(right = "#2b6cb0", left        = "#c53030")
STATE_COLS  <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")

DODGE       <- position_dodge(width = 0.14)
DODGE_WIDE  <- position_dodge(width = 0.35)
ANNOT_SIZE  <- 2.6      # matched to base_size = 9

# ---- Helpers ---------------------------------------------------------------

# Saves only when SAVE_FIGS is TRUE; always prints the plot.
save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot,
           width = width, height = height, dpi = dpi)
    message("saved: ", file.path(FIG_DIR, name))
  }
  invisible(plot)
}

# emmeans names the CI columns lower.CL/upper.CL with finite df, but
# asymp.LCL/asymp.UCL when df are infinite -> normalise both cases.
# Returns a tibble so that print(n = Inf) works downstream.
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
    # LEVEL ORDER matters: it defines the direction of every contrast below
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    state      = factor(state, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

# Design check: look for empty or badly unbalanced cells before fitting.
cat("\n-- Trial counts per cell --\n")
print(with(dat, table(muscle, hemisphere, state)))
print(with(dat, table(muscle, posture, state)))

cat(sprintf("\nn = %d trials from %d participants\n",
            nrow(dat), dplyr::n_distinct(dat$subject)))

# =============================================================================
# 2. FIT THE MODEL
#
# Random structure: (1 + hemisphere | subject)
#   - subject-specific intercept  = between-subject differences in overall
#     corticospinal excitability
#   - subject-specific hemisphere slope = between-subject differences in the
#     asymmetry itself, with the intercept-slope correlation estimated
# This is the appropriate structure when every subject is measured on both
# hemispheres: it prevents the hemisphere effect from being over-confident.
# =============================================================================

# mod <- lmer(
#   log_mep ~ hemisphere * state * posture * muscle + (1 + hemisphere | subject),
#   data    = dat,
#   REML    = TRUE,                                # unbiased variance components
#   control = lmerControl(optimizer = "bobyqa",    # more stable than the default
#                         optCtrl   = list(maxfun = 2e5))
# )

mod <- lmer(
  log_mep ~ hemisphere * state * posture * muscle + (1 + hemisphere + state + posture + muscle | subject),
  data    = dat,
  REML    = TRUE,                                # unbiased variance components
  control = lmerControl(optimizer = "bobyqa",    # more stable than the default
                        optCtrl   = list(maxfun = 2e5))
)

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
# =============================================================================

emm_hsm <- emmeans(mod, ~ hemisphere | muscle * state)

con_hsm <- contrast(emm_hsm, method = "pairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

cat("\n-- Hemispheric contrasts (right - left), averaged over posture --\n")
print(con_hsm |>
        select(contrast, muscle, state, estimate,
               ratio, ratio_lo, ratio_hi, p.value, p_holm),
      n = Inf)

# ---- The interaction itself -------------------------------------------------
# Comparing two p-values across cells is NOT a test of the interaction.
# This tests whether the right-left ratio DIFFERS between rest and contraction,
# separately for each muscle. Requested unadjusted and Holm-corrected
# explicitly, because `| muscle` would otherwise create three families of size
# one and any built-in adjustment would be the identity.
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
# between two postures (e.g. N45 / 0deg).
#
# Posture has 3 levels, so the three pairwise comparisons form a complete
# pairwise family within each cell; Holm is applied by emmeans within each
# `by` group.
# =============================================================================

emm_spm <- emmeans(mod, ~ posture | state * muscle)

con_spm <- contrast(emm_spm, method = "revpairwise", adjust = "holm") |>
  tidy_emm() |>
  add_ratio()

cat("\n-- Posture contrasts, within each state x muscle cell --\n")
print(con_spm |>
        select(contrast, state, muscle, estimate,
               ratio, ratio_lo, ratio_hi, p.value),
      n = Inf)

# ---- The interaction itself -------------------------------------------------
# Tests whether the state effect (contraction - rest) differs BETWEEN postures,
# per muscle: a ratio of ratios on the log scale.
int_spm <- contrast(emmeans(mod, ~ state * posture | muscle),
                    interaction = c("revpairwise", "revpairwise"),
                    adjust = "holm") |>
  tidy_emm() |>
  mutate(ratio_of_ratios = exp(estimate),
         rr_lo           = exp(lower),
         rr_hi           = exp(upper))

cat("\n-- Interaction contrasts: does the state effect differ across postures? --\n")
print(int_spm, n = Inf)


# =============================================================================
# 4. FIGURES
#
# Rationale: every reported finding is an INTERACTION. Grouped bar charts force
# the reader to compare heights and visually hide crossings, so the strategy is:
#   (i)  interaction plots with connecting lines -> non-parallelism IS the effect
#   (ii) contrast plots on the ratio scale       -> plots exactly what was tested
#
# The y axis is always log10 because the model is additive on the log scale:
# equal vertical distances then correspond to equal multiplicative effects.
# =============================================================================

# ---- Model-estimated means and the raw data behind them --------------------
emm_hs <- emmeans(mod, ~ hemisphere * state | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean),   # geometric mean, back-transformed to mV
         lo  = exp(lower),
         hi  = exp(upper))

emm_sp <- emmeans(mod, ~ state * posture | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean),
         lo  = exp(lower),
         hi  = exp(upper))

# Per-subject geometric means: the observed data underlying the estimates.
d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, state) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

d_subj_sp <- dat |>
  group_by(subject, muscle, posture, state) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")


# -----------------------------------------------------------------------------
# 4a. hemisphere x state, FPB only
# -----------------------------------------------------------------------------
d_fpb      <- filter(emm_hs,    muscle == "FPB")
d_subj_fpb <- filter(d_subj_hs, muscle == "FPB")

# Cell-wise p-values are descriptive and are labelled as unadjusted, positioned
# above the highest CI of each state.
p_ann <- con_hsm |>
  filter(muscle == "FPB") |>
  mutate(label = sprintf("p = %.3f (unadj.)", p.value)) |>
  left_join(d_fpb |>
              group_by(state) |>
              summarise(ytop = max(hi), .groups = "drop"),
            by = "state")

p_int <- ggplot(d_fpb, aes(x = state, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  # background: individual subjects, thin lines connecting rest -> contraction
  geom_line(data = d_subj_fpb,
            aes(group = interaction(subject, hemisphere)),
            alpha = 0.18, linewidth = 0.4) +
  geom_point(data = d_subj_fpb, alpha = 0.25, size = 1.2, position = DODGE) +
  # foreground: estimated marginal means with 95% CI.
  # These CIs already account for the random-effect structure (not raw SEM).
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 3, position = DODGE) +
  geom_text(data = p_ann, inherit.aes = FALSE,
            aes(x = state, y = ytop * 1.12, label = label),
            size = ANNOT_SIZE) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "State", y = "MEP amplitude (mV, back-transformed)",
       title    = "FPB: hemispheric asymmetry shifts with muscle state",
       subtitle = "Estimated marginal means (95% CI) over per-subject geometric means")

save_fig(p_int, "fpb_interaction.png", width = 5.5, height = 4.2)


# -----------------------------------------------------------------------------
# 4b. The effect itself: right/left ratio at rest vs during contraction.
#     The annotation reports the INTERACTION contrast (int_hsm), which is the
#     confirmatory test, rather than the two cell-wise p-values.
#     geom_errorbar(orientation = "y") replaces the deprecated geom_errorbarh().
# -----------------------------------------------------------------------------
d_ratio <- filter(con_hsm, muscle == "FPB")
rr_fpb  <- filter(int_hsm, muscle == "FPB")

rr_label <- sprintf("state x hemisphere: RR = %.2f [%.2f, %.2f], Holm p = %s",
                    rr_fpb$ratio_of_ratios, rr_fpb$rr_lo, rr_fpb$rr_hi,
                    format.pval(rr_fpb$p_holm, digits = 2, eps = 0.001))

p_ratio <- ggplot(d_ratio, aes(x = ratio, y = state)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.5) +
  annotate("text", x = 1, y = 2.45, size = ANNOT_SIZE, label = rr_label) +
  scale_x_log10() +
  coord_cartesian(ylim = c(0.6, 2.6), clip = "off") +
  labs(x = "MEP ratio, right / left (log scale)", y = "State",
       title    = "FPB: state-dependence of the hemispheric asymmetry",
       subtitle = "Ratio > 1 favours the right hemisphere; dashed line = no asymmetry")

save_fig(p_ratio, "fpb_ratio.png", width = 5.5, height = 3.2)


# -----------------------------------------------------------------------------
# 4c. Combined manuscript figure for the hemispheric result
# -----------------------------------------------------------------------------
p_hsm_combined <- (p_int / p_ratio) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(p_hsm_combined, "fpb_combined.png", width = 6, height = 7.5)


# -----------------------------------------------------------------------------
# 4d. All muscles: shows that the state-dependence is muscle-specific
# -----------------------------------------------------------------------------
p_all <- ggplot(emm_hs, aes(x = state, y = mep,
                            colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_hs, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35) +
  geom_point(data = d_subj_hs, alpha = 0.20, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "State", y = "MEP amplitude (mV, back-transformed)",
       title    = "Hemispheric asymmetry by muscle",
       subtitle = "Divergence between states differs across muscles")

save_fig(p_all, "all_muscles_interaction.png", width = 9, height = 3.6)


# -----------------------------------------------------------------------------
# 4e. Forest plot: every hemispheric contrast in one panel
# -----------------------------------------------------------------------------
p_forest <- ggplot(con_hsm, aes(x = ratio, y = state, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.10, linewidth = 0.6,
                position = position_dodge(0.5)) +
  geom_point(size = 2.8, position = position_dodge(0.5)) +
  scale_x_log10() +
  scale_colour_manual(values = MUSCLE_COLS, name = "Muscle") +
  labs(x = "MEP ratio, right / left (log scale)", y = "State",
       title    = "Hemispheric contrasts across all muscle x state cells",
       subtitle = "Unadjusted 95% CI; see con_hsm$p_holm for corrected p-values")

save_fig(p_forest, "contrasts_forest.png", width = 6, height = 3.4)


# -----------------------------------------------------------------------------
# 4f. state x posture x muscle: means
#     Posture on x, state as colour, faceted by muscle.
#     Panel-to-panel differences in the shape of each coloured line = the 3-way.
# -----------------------------------------------------------------------------
p_spm <- ggplot(emm_sp, aes(x = posture, y = mep,
                            colour = state, group = state)) +
  geom_point(data = d_subj_sp, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_log10() +
  scale_colour_manual(values = STATE_COLS, name = "State") +
  labs(x = "Posture", y = "MEP amplitude (mV, back-transformed)",
       title    = "MEP amplitude across postures and states",
       subtitle = "Estimated marginal means (95% CI); non-parallel lines = interaction")

save_fig(p_spm, "spm_interaction.png", width = 9, height = 3.6)


# -----------------------------------------------------------------------------
# 4g. state x posture x muscle: the contrasts themselves.
#     One point per posture pair, coloured by state, faceted by muscle.
#     A pair whose CI excludes 1 differs between those two postures; a colour
#     separation within a facet is the state x posture interaction.
# -----------------------------------------------------------------------------
p_fac <- ggplot(con_spm, aes(x = ratio, y = contrast, colour = state)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.6,
                position = position_dodge(0.5)) +
  geom_point(size = 2.8, position = position_dodge(0.5)) +
  facet_wrap(~ muscle) +
  scale_x_log10() +
  scale_colour_manual(values = STATE_COLS, name = "State") +
  labs(x = "MEP ratio between postures (log scale)", y = "Posture contrast",
       title    = "Posture contrasts within each state and muscle",
       subtitle = "Dashed line = no difference (Holm-adjusted 95% CI within each cell)")

save_fig(p_fac, "spm_posture_contrasts.png", width = 9, height = 3.8)


# -----------------------------------------------------------------------------
# 4h. Combined manuscript figure for the posture result
# -----------------------------------------------------------------------------
p_spm_combined <- (p_spm / p_fac) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(p_spm_combined, "spm_combined.png", width = 9, height = 7.4)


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


# =============================================================================
# END OF SCRIPT
#
# Reporting reminders:
#  1. FULL_DF = FALSE -> contrasts are asymptotic. Report z, not t, and state
#     that Satterthwaite df were unavailable because n exceeded the lmerTest
#     limit.
#  2. State the averaging explicitly: hemispheric contrasts are averaged over
#     posture; posture contrasts are averaged over hemisphere.
#  3. State the adjustment for each family: int_hsm and con_hsm carry an
#     explicit Holm column; con_spm and int_spm are Holm-adjusted by emmeans
#     within each `by` group.
#  4. Claims about a change in asymmetry rest on int_hsm, not on a comparison
#     of two cell-wise p-values. con_hsm is descriptive.
# =============================================================================

'''
TO-DO list:


2. Problema 2 — Estrutura aleatória incompleta

Diagnóstico. Só hemisphere tem slope aleatório. Por isso hemisphere é testado com 13 df e 
todo o resto com 9718 df — ou seja, state, posture e todas as interações são testadas contra
 variabilidade de trial, ignorando que existem apenas 14 unidades independentes.
-> Checar se a comparação de modelos não verificou isso.
Regra: adote o modelo mais complexo que (i) converge, (ii) não é singular, (iii) melhora o LRT.


ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
FORM  <- log_mep ~ hemisphere * state * posture * muscle

# M0: atual (referencia)
m0 <- lmer(update(FORM, . ~ . + (1 + hemisphere | subject)),
           data = dat_clean, REML = TRUE, control = ctrl)

# M1: + state
m1 <- lmer(update(FORM, . ~ . + (1 + hemisphere + state || subject)),
           data = dat_clean, REML = TRUE, control = ctrl)

# M2: + posture  <- minimo necessario para responder Q2 honestamente
m2 <- lmer(update(FORM, . ~ . + (1 + hemisphere + state + posture || subject)),
           data = dat_clean, REML = TRUE, control = ctrl)

# M3: + muscle (14 sujeitos podem nao sustentar; teste)
m3 <- lmer(update(FORM, . ~ . + (1 + hemisphere + state + posture + muscle || subject)),
           data = dat_clean, REML = TRUE, control = ctrl)

anova(m0, m1, m2, m3, refit = FALSE)   # LRT em REML: valido para efeitos aleatorios

sapply(list(m0 = m0, m1 = m1, m2 = m2, m3 = m3), isSingular, tol = 1e-4)


3. Problema 4 — weights nas médias marginais

Diagnóstico. Seu desenho é desbalanceado (right 896 vs. left 802 em repouso; 0=572, N45=563, P45=563). O default weights = "equal" do emmeans para fatores... na verdade o default é "equal" para ~ factor, mas não é garantido em todas as chamadas com by. Torne explícito para eliminar a ambiguidade:
r

EMM_ARGS <- list(weights = "equal")   # medias do DESENHO, nao ponderadas por n

Aplique em todas as chamadas:
r

emm_hsm <- emmeans(mod, ~ hemisphere | muscle * state, weights = "equal")
emm_spm <- emmeans(mod, ~ posture    | state * muscle, weights = "equal")

4. Problema 6 — Falta a resposta marginal de cada pergunta

Diagnóstico. Você nunca reporta o efeito global de hemisfério nem de postura como contraste com razão e IC.

Correção:
r

# Q1: efeito global de hemisferio
con_h_main <- contrast(emmeans(mod, ~ hemisphere, weights = "equal"),
                       "pairwise", adjust = "none") |>
  tidy_emm() |> add_ratio()

# Q2: efeito global de postura
con_p_main <- contrast(emmeans(mod, ~ posture, weights = "equal"),
                       "revpairwise", adjust = "holm") |>
  tidy_emm() |> add_ratio()

# Mapa dos moderadores: responde diretamente "depende de outro fator?"
jt <- joint_tests(mod) |> as_tibble()
cat("\n== Moderadores de HEMISPHERE ==\n"); print(filter(jt, grepl("hemisphere", `model term`)))
cat("\n== Moderadores de POSTURE ==\n");    print(filter(jt, grepl("posture",    `model term`)))

5. Problema 8 — Unidade errada (mV → µV)

Problema 9 — Levene aplicado ao objeto errado

Diagnóstico. leveneTest(res ~ dat[[g]]) usa dat, mas os resíduos vêm do modelo ajustado em dat_clean. Após a exclusão do problema 1, os comprimentos não vão bater (ou pior, vão bater por acidente e alinhar errado).

Correção:
r

DAT_FIT <- model.frame(mod)          # exatamente as linhas usadas no fit
res     <- residuals(mod)

for (g in c("muscle", "hemisphere", "state", "posture")) {
  lv <- car::leveneTest(res ~ DAT_FIT[[g]])
  cat(sprintf("  %-11s F = %6.2f, p = %.4f\n", g, lv$`F value`[1], lv$`Pr(>F)`[1]))
}

O mesmo vale para o resumo de resíduos por sujeito e a tabela de resíduos padronizados — use DAT_FIT, nunca dat.

APÓS ISSO, CHECAR NOVAMENTE A ROTINA E OS DADOS.