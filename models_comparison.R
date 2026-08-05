# =============================================================================
# MEP ~ hemisphere x type x condition x muscle | log scale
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

# ---- 0b. Helper: diagnose fit health ---------------------------------------
# Returns one row per model: singular fit, convergence warnings, max gradient.
# max_grad < 0.002 and singular == FALSE and n_warn == 0  ->  healthy fit.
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

# ---- 0c. Helper: extract random-effects term from a fitted model ------------
# Returns e.g. "(1 + hemisphere | subject)" so Step 2 can reuse the chosen RE.
re_term <- function(model) {
  bars <- findbars(formula(model))
  paste0("(", vapply(bars, deparse, character(1)), ")", collapse = " + ")
}

# ---- 1. Data ----------------------------------------------------------------
df <- read_csv("data/results_reprocessed_all_trials_cleaned.csv", show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(hemisphere),
    type       = factor(type,      levels = c("R", "C")),
    condition  = factor(condition),
    muscle     = factor(muscle,    levels = c("FCR", "ECR", "FPB"))
  )

# =============================================================================
# STEP 1 — RANDOM-EFFECT STRUCTURE  (fixed part constant, REML, refit = FALSE)
# =============================================================================
FX <- log_mep ~ hemisphere * type * condition * muscle

r_int     <- lmer(update(FX, . ~ . + (1 | subject)),                                   df, REML = TRUE, control = CTRL)
r_slope   <- lmer(update(FX, . ~ . + (1 + hemisphere | subject)),                      df, REML = TRUE, control = CTRL)
r_ht      <- lmer(update(FX, . ~ . + (1 + hemisphere + type | subject)),               df, REML = TRUE, control = CTRL)
r_htc     <- lmer(update(FX, . ~ . + (1 + hemisphere + type + condition | subject)),   df, REML = TRUE, control = CTRL)
r_htcm    <- lmer(update(FX, . ~ . + (1 + hemisphere + type + condition + muscle | subject)),   df, REML = TRUE, control = CTRL)
r_hsmp    <- lmer(update(FX, . ~ . + (1 + hemisphere * type + muscle + condition | subject)),   df, REML = TRUE, control = CTRL)

rand_mods <- list(r_int = r_int, r_slope = r_slope,
                  r_ht = r_ht, r_htc = r_htc, r_htcm = r_htcm,
                  r_hsmp = r_hsmp)

cat("\n-- Fit health: random structures --\n")
print(fit_health(rand_mods))

cat("\n-- LRT: random structures --\n")
print(anova(r_int, r_slope, r_ht, r_htc, r_htcm, r_hsmp, refit = FALSE))

cat("\n-- Information criteria --\n")
print(compare_performance(r_int, r_slope, r_ht, r_htc, r_htcm, r_hsmp, rank = TRUE))


r_hsmp@optinfo$conv$opt  # deve ser 0 (convergência OK) - confirmation


# =============================================================================
# STEP 2 — DECIDE THE BEST RANDOM EFFECTS TERM
# =============================================================================

# -> pick the richest NON-singular, converged structure supported by LRT/AIC.
#    EDIT this single line after inspecting fit_health + LRT; Step 2 follows it.
random_best <- r_hsmp    # <-- EDIT ME (e.g. r_int, r_slope0, r_ht0, r_htc, ...)

# Build the RE string that Step 2 will reuse for every fixed-structure model.
RE  <- re_term(random_best)
cat("\n-- Random structure carried into Step 2 --\n")
cat(RE, "\n")

# =============================================================================
# STEP 3 — FIXED-EFFECT STRUCTURE  (random part constant, ML, REML = FALSE)
# =============================================================================
# Fixed parts only; the chosen RE (from Step 1) is appended programmatically.
add_re <- function(fixed_rhs) {
  reformulate(c(fixed_rhs, RE), response = "log_mep")
}

f_full  <- add_re("hemisphere * type * condition * muscle")
f_hyp   <- add_re(c("hemisphere * muscle", "type", "condition"))
f_hxm_t <- add_re(c("hemisphere * muscle * type", "condition"))
f_add   <- add_re(c("hemisphere", "type", "condition", "muscle"))

m_full  <- lmer(f_full,  df, REML = FALSE, control = CTRL)
m_hyp   <- lmer(f_hyp,   df, REML = FALSE, control = CTRL)
m_hxm_t <- lmer(f_hxm_t, df, REML = FALSE, control = CTRL)
m_add   <- lmer(f_add,   df, REML = FALSE, control = CTRL)

fix_mods <- list(m_add = m_add, m_hyp = m_hyp, m_hxm_t = m_hxm_t,
                 m_full = m_full)

cat("\n-- Fit health: fixed structures --\n")
health <- fit_health(fix_mods)
print(health)

# Warn loudly if any candidate is unhealthy: its comparison is unreliable.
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