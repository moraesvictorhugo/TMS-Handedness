# =============================================================================
# MEP amplitude ~ hemisphere * condition * posture * muscle
# Minimal script: data, model, emmeans and pairs
# =============================================================================

library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)

options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)
emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000,
            lmer.df = "satterthwaite")

POSTURE_LEVELS <- c("N45", "0", "P45")
MUSCLE_LEVELS  <- c("FCR", "ECR", "FPB")

# ---- Data --------------------------------------------------------------------
dat <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    subject    = factor(subject),
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    condition  = factor(condition, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture, levels = POSTURE_LEVELS),
    muscle     = factor(muscle, levels = MUSCLE_LEVELS)
  )

# ---- Model -------------------------------------------------------------------
mod <- lmer(log(MEP_amplitude) ~ hemisphere * condition * posture * muscle +
              (1 + hemisphere + condition + posture + muscle | subject),
            data = dat, REML = TRUE,
            control = lmerControl(optimizer = "bobyqa",
                                  optCtrl = list(maxfun = 2e5)))

# ---- A: hemisphere x condition, per muscle -----------------------------------
emm_A <- emmeans(mod, ~ hemisphere | condition * muscle, type = "response")
emm_A
pairs(emm_A, adjust = "BH")

emmip(mod, hemisphere ~ condition | muscle, CIs = TRUE, type = "response") +
  labs(title = "A: hemisphere x condition, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# --- A1: interaction contrast (ratio of ratios) -------------------------------

emm_A1 <- emmeans(mod, ~ hemisphere * condition | muscle)

RR_A1 <- contrast(
  emm_A1,
  interaction = c("pairwise", "revpairwise"),
  adjust = "BH")

summary(RR_A1, type = "response", infer = c(TRUE, TRUE))

# ---- B: posture x hemisphere, per muscle -------------------------------------
emm_B <- emmeans(mod, ~ posture | hemisphere * muscle, type = "response")
emm_B
pairs(emm_B, adjust = "BH")

emm_B1 <- emmeans(mod, ~ hemisphere | posture * muscle, type = "response")
emm_B1
pairs(emm_B1, adjust = "BH")

emmip(mod, hemisphere ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "B: posture x hemisphere, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# --- B1: interaction contrast (ratio of ratios) -------------------------------

emm_B2 <- emmeans(mod, ~ hemisphere * posture | muscle)

RR_B2 <- contrast(
  emm_B2,
  interaction = c("pairwise", "revpairwise"),
  adjust = "BH")

summary(RR_B2, type = "response", infer = c(TRUE, TRUE))

# ---- C: posture x hemisphere, per condition ----------------------------------
emm_C <- emmeans(mod, ~ posture | condition * hemisphere, type = "response")
emm_C
pairs(emm_C, adjust = "BH")

emmip(mod, hemisphere ~ posture | condition, CIs = TRUE, type = "response") +
  labs(title = "C: posture x hemisphere, per condition",
       y = "MEP amplitude (uV, back-transformed)")

# --- C1: interaction contrast (ratio of ratios) -------------------------------
emm_C1 <- emmeans(mod, ~ posture * hemisphere | condition)

RR_C <- contrast(
  emm_C1,
  interaction = c("pairwise", "revpairwise"),
  adjust = "BH")

summary(RR_C, type = "response", infer = c(TRUE, TRUE))

# ---- D: posture x muscle, per hemisphere -------------------------------------
emm_D <- emmeans(mod, ~ posture | muscle * hemisphere, type = "response")
emm_D
pairs(emm_D, adjust = "BH")

emmip(mod, posture ~ muscle | hemisphere, CIs = TRUE, type = "response") +
  labs(title = "D: posture x muscle, per hemisphere",
       y = "MEP amplitude (uV, back-transformed)")

# ---- E: condition x posture, per muscle --------------------------------------
emm_E <- emmeans(mod, ~ posture | condition * muscle, type = "response")
emm_E
pairs(emm_E, adjust = "BH")

emmip(mod, condition ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "E: condition x posture, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# ---- F: hemisphere x condition, per posture (Non-Signif)----------------------
emm_F <- emmeans(mod, ~ hemisphere | condition * posture, type = "response")
emm_F
pairs(emm_F, adjust = "BH")

emmip(mod, hemisphere ~ condition | posture, CIs = TRUE, type = "response") +
  labs(title = "F: hemisphere x condition, per posture",
       y = "MEP amplitude (uV, back-transformed)")