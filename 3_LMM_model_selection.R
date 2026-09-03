# =============================================================================
# MEP ~ hemisphere x condition x posture x muscle | log scale
# MODEL COMPARISON ONLY: random structure (REML) + fixed structure (ML)
# Project: TMS-Handedness
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(performance)

options(contrasts = c("contr.sum", "contr.poly"))
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# ---- 0a. Helper: diagnose fit health ----------------------------------------
# Returns one row per model: singular fit, convergence warnings, max gradient.
# Rule of thumb: max_grad < 0.002 & singular == FALSE & n_warn == 0 -> healthy.
fit_health <- function(models) {
  do.call(rbind, lapply(names(models), function(nm) {
    m    <- models[[nm]]
    conv <- m@optinfo$conv$lme4$messages
    grad <- tryCatch(max(abs(m@optinfo$derivs$gradient)), error = function(e) NA)
    data.frame(
      model     = nm,
      singular  = isSingular(m, tol = 1e-4),
      n_warn    = length(conv),
      max_grad  = round(grad, 5),
      messages  = if (length(conv)) paste(conv, collapse = " | ") else "",
      row.names = NULL
    )
  }))
}

# ---- 0b. Helper: extract random-effects term from a fitted model ------------
# Returns e.g. "(1 + hemisphere | subject)" so Step 3 can reuse the chosen RE.
re_term <- function(model) {
  bars <- findbars(formula(model))
  paste0("(", vapply(bars, deparse, character(1)), ")", collapse = " + ")
}

# =============================================================================
# 1. DATA
# =============================================================================
df <- read_csv("data/results_reprocessed_all_trials_cleaned.csv", show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(hemisphere),
    condition  = factor(condition, levels = c("R", "C")),
    posture    = factor(posture),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

# =============================================================================
# STEP 1 — RANDOM-EFFECT STRUCTURE  (fixed part constant, REML, refit = FALSE)
# =============================================================================
FX <- log_mep ~ hemisphere * posture * condition * muscle

r_int   <- lmer(update(FX, . ~ . + (1 | subject)),
                 df, REML = TRUE, control = CTRL)
r_slope <- lmer(update(FX, . ~ . + (1 + hemisphere | subject)),
                 df, REML = TRUE, control = CTRL)
r_ht    <- lmer(update(FX, . ~ . + (1 + hemisphere + condition | subject)),
                 df, REML = TRUE, control = CTRL)
r_htc   <- lmer(update(FX, . ~ . + (1 + hemisphere + condition + posture | subject)),
                 df, REML = TRUE, control = CTRL)
r_htcm  <- lmer(update(FX, . ~ . + (1 + hemisphere + condition + posture + muscle | subject)),
                 df, REML = TRUE, control = CTRL)

rand_mods <- list(r_int = r_int, r_slope = r_slope,
                   r_ht = r_ht, r_htc = r_htc, r_htcm = r_htcm)

cat("\n-- Fit health: random structures --\n")
print(fit_health(rand_mods))

cat("\n-- LRT: random structures --\n")
print(anova(r_int, r_slope, r_ht, r_htc, r_htcm, refit = FALSE))

cat("\n-- Information criteria --\n")
print(compare_performance(r_int, r_slope, r_ht, r_htc, r_htcm, rank = TRUE))

# Sanity check on the richest candidate before selecting it below.
r_htcm@optinfo$conv$opt  # must be 0 (converged)
isSingular(r_htcm)       # must be FALSE

# =============================================================================
# STEP 2 — SELECT THE RANDOM-EFFECTS STRUCTURE
# =============================================================================

# Pick the richest NON-singular, converged structure supported by LRT/AIC.
# EDIT this single line after inspecting fit_health + LRT; Step 3 follows it.
random_best <- r_htcm  # <-- EDIT

# Build the RE string reused by every fixed-structure model in Step 3.
RE <- re_term(random_best)
cat("\n-- Random structure carried into Step 3 --\n")
cat(RE, "\n")

# =============================================================================
# STEP 3 — FIXED-EFFECT STRUCTURE  (random part constant, ML, REML = FALSE)
# =============================================================================
# Fixed parts only; the chosen RE (from Step 2) is appended programmatically.
add_re <- function(fixed_rhs) {
  reformulate(c(fixed_rhs, RE), response = "log_mep")
}

f_full  <- add_re("hemisphere * condition * posture * muscle")
f_hyp   <- add_re(c("hemisphere * muscle", "condition", "posture"))
f_hxm_t <- add_re(c("hemisphere * muscle * condition", "posture"))
f_add   <- add_re(c("hemisphere", "condition", "posture", "muscle"))

m_full  <- lmer(f_full,  df, REML = FALSE, control = CTRL)
m_hyp   <- lmer(f_hyp,   df, REML = FALSE, control = CTRL)
m_hxm_t <- lmer(f_hxm_t, df, REML = FALSE, control = CTRL)
m_add   <- lmer(f_add,   df, REML = FALSE, control = CTRL)

fix_mods <- list(m_add = m_add, m_hyp = m_hyp, m_hxm_t = m_hxm_t,
                  m_full = m_full)

cat("\n-- Fit health: fixed structures --\n")
health <- fit_health(fix_mods)
print(health)

# Flag unhealthy fits: their comparison metrics are unreliable.
bad <- health$model[health$singular | health$n_warn > 0 |
                     (!is.na(health$max_grad) & health$max_grad > 0.002)]
if (length(bad))
  warning("Unhealthy fits (interpret with caution): ", paste(bad, collapse = ", "))

cat("\n-- Fixed-structure comparison (ML) --\n")
print(compare_performance(m_add, m_hyp, m_hxm_t, m_full,
                           metrics = c("AIC", "BIC", "R2"), rank = TRUE))

cat("\n-- Nested LRTs --\n")
print(anova(m_add, m_hyp))
print(anova(m_hyp, m_hxm_t))
print(anova(m_hxm_t, m_full))