# =============================================================================
# SENSITIVITY ANALYSIS - per-cell means of log(MEP)
# Model: mean log-MEP ~ hemisphere x condition x posture x muscle
#
# Robustness check on the main trial-level analysis (5_LMM_ANOVA.R).
# Each participant contributes ONE value per design cell: the mean of the
# log-MEPs of its trials (i.e. the geometric mean on the raw scale). All cells
# then carry the same weight, so cells with many trials do not dominate.
#
# Two random-effect structures are fitted and checked:
#   A. full   (1 + hemisphere + condition + posture + muscle | subject)
#   B. simple (1 | subject)
# The simplest healthy model (converged + non-singular) is kept. Model A
# reproduces the random structure of the main analysis; with 14 subjects it is
# expected to be too rich -> fall back to Model B.
#
# Project : TMS-Handedness
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)      # p-values / Type III ANOVA for lmer

# Same sum-to-zero coding as the main analysis -> interpretable Type III effects
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# n = 504 is below the lmerTest default limit (3000), so Satterthwaite df is
# already applied; the options below keep the script explicit and consistent
# with 5_LMM_ANOVA.R.
options(lmerTest.limit = 12000)

# Same optimiser settings as the main analysis
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# ---- 1. Data: one mean of log(MEP) per subject and design cell -------------
dat_agg <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                    show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(log_mep = log(MEP_amplitude)) |>   # log needs x > 0
  group_by(subject, hemisphere, condition, posture, muscle) |>
  summarise(mean_log_mep = mean(log_mep),   # one value per cell, equal weight
            n_trials     = n(),             # kept only for information
            .groups      = "drop") |>
  mutate(
    subject    = factor(subject),
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    condition  = factor(condition, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

# ---- 2. Data checks ---------------------------------------------------------
# Full within-subject design: each subject should contribute 36 cells
# (2 hemisphere x 2 condition x 3 posture x 3 muscle).
cat(sprintf("n = %d cells from %d participants (36 cells expected per subject)\n",
            nrow(dat_agg), n_distinct(dat_agg$subject)))
cat(sprintf("trials averaged per cell: min %d, median %.0f, max %d\n",
            min(dat_agg$n_trials), median(dat_agg$n_trials),
            max(dat_agg$n_trials)))

# ---- 3. Fit both random-effect structures ----------------------------------
# One-line fit health helper: singularity, convergence warnings, max gradient.
fit_health <- function(model) {
  conv <- model@optinfo$conv$lme4$messages
  grad <- tryCatch(max(abs(model@optinfo$derivs$gradient)),
                   error = function(e) NA)
  data.frame(
    singular = isSingular(model, tol = 1e-4),
    n_warn   = length(conv),
    max_grad = round(grad, 5),
    messages = if (length(conv)) paste(conv, collapse = " | ") else "(none)"
  )
}

# Model A - full random structure, identical to the main analysis
modA <- tryCatch(
  lmer(mean_log_mep ~ hemisphere * condition * posture * muscle +
         (1 + hemisphere + condition + posture + muscle | subject),
       data = dat_agg, REML = TRUE, control = CTRL),
  error = function(e) NULL    # a failed fit must not stop the script
)

# Model B - simplest random structure (subject random intercept only)
modB <- lmer(mean_log_mep ~ hemisphere * condition * posture * muscle +
               (1 | subject),
             data = dat_agg, REML = TRUE, control = CTRL)

cat("\n-- Fit health: Model A (full random structure) --\n")
print(if (is.null(modA)) "fitting failed (error)" else fit_health(modA))
cat("\n-- Fit health: Model B (simple random structure) --\n")
print(fit_health(modB))

# ---- 4. Choose the model -----------------------------------------------------
# Prefer Model A when healthy; otherwise use the simplest model.
a_healthy <- !is.null(modA) &&
  !isSingular(modA, tol = 1e-4) &&
  length(modA@optinfo$conv$lme4$messages) == 0

mod_sens <- if (a_healthy) modA else modB
cat("\nModel used for the Type III ANOVA:",
    if (a_healthy) "A (full random structure)" else "B (simple random structure)",
    "\n")

# ---- 5. Type III ANOVA (Satterthwaite) ---------------------------------------
av3 <- anova(mod_sens, type = 3, ddf = "Satterthwaite")
cat("\n-- Type III ANOVA --\n")
print(av3)
