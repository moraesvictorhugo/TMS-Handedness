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

# ---- 1. Data ----------------------------------------------------------------
df <- read_csv("data/results_reprocessed_all_trials.csv", show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(hemisphere),
    type       = factor(type,      levels = c("R", "C")),
    condition  = factor(condition),
    muscle     = factor(muscle,    levels = c("FRC", "ECR", "FPB"))
  )

# =============================================================================
# STEP 1 — RANDOM-EFFECT STRUCTURE  (fixed part constant, REML, refit = FALSE)
# =============================================================================
FX <- log_mep ~ hemisphere * type * condition * muscle

r_int    <- lmer(update(FX, . ~ . + (1 | subject)),               df, REML = TRUE, control = CTRL)
r_slope0 <- lmer(update(FX, . ~ . + (1 + hemisphere || subject)), df, REML = TRUE, control = CTRL)
r_slope  <- lmer(update(FX, . ~ . + (1 + hemisphere | subject)),  df, REML = TRUE, control = CTRL)

rand_mods <- list(r_int = r_int, r_slope0 = r_slope0, r_slope = r_slope)

cat("\n-- Fit health: random structures --\n")
print(fit_health(rand_mods))

cat("\n-- LRT: random structures --\n")
print(anova(r_int, r_slope0, r_slope, refit = FALSE))

cat("\n-- Information criteria --\n")
print(compare_performance(r_int, r_slope0, r_slope, rank = TRUE))

# -> pick the richest NON-singular, converged structure supported by LRT/AIC.
random_best <- r_slope    # <-- EDIT after inspecting fit_health + LRT

# =============================================================================
# STEP 2 — FIXED-EFFECT STRUCTURE  (random part constant, ML, REML = FALSE)
# =============================================================================
f_full   <- log_mep ~ hemisphere * type * condition * muscle + (1 + hemisphere | subject)
f_3way   <- log_mep ~ hemisphere * type * muscle + condition + (1 + hemisphere | subject)
f_hyp    <- log_mep ~ hemisphere * muscle + type + condition + (1 + hemisphere | subject)
f_hxm_t  <- log_mep ~ hemisphere * muscle * type + condition + (1 + hemisphere | subject)
f_add    <- log_mep ~ hemisphere + type + condition + muscle + (1 + hemisphere | subject)

m_full  <- lmer(f_full,  df, REML = FALSE, control = CTRL)
m_3way  <- lmer(f_3way,  df, REML = FALSE, control = CTRL)
m_hyp   <- lmer(f_hyp,   df, REML = FALSE, control = CTRL)
m_hxm_t <- lmer(f_hxm_t, df, REML = FALSE, control = CTRL)
m_add   <- lmer(f_add,   df, REML = FALSE, control = CTRL)

fix_mods <- list(m_add = m_add, m_hyp = m_hyp, m_hxm_t = m_hxm_t,
                 m_3way = m_3way, m_full = m_full)

cat("\n-- Fit health: fixed structures --\n")
health <- fit_health(fix_mods)
print(health)

# Warn loudly if any candidate is unhealthy: its comparison is unreliable.
bad <- health$model[health$singular | health$n_warn > 0 | health$max_grad > 0.002]
if (length(bad))
  warning("Unhealthy fits (interpret with caution): ", paste(bad, collapse = ", "))

cat("\n-- Fixed-structure comparison (ML) --\n")
print(compare_performance(m_add, m_hyp, m_hxm_t, m_3way, m_full,
                          metrics = c("AIC", "BIC", "R2"), rank = TRUE))

cat("\n-- Nested LRTs --\n")
print(anova(m_add, m_hyp))
print(anova(m_hyp, m_hxm_t))
print(anova(m_hxm_t, m_full))