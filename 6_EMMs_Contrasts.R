# =============================================================================
# MEP amplitude ~ hemisphere * condition * posture * muscle
# Minimal script: data, model, emmeans and pairs
# =============================================================================

library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)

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
    log_mep    = log(MEP_amplitude),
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

# ---- B: posture x hemisphere, per condition ------------------------------------
emm_B <- emmeans(mod, ~ posture | condition * hemisphere, type = "response")
emm_B
pairs(emm_B, adjust = "BH")

emmip(mod, hemisphere ~ posture | condition, CIs = TRUE, type = "response") +
  labs(title = "B: posture x hemisphere, per condition",
       y = "MEP amplitude (uV, back-transformed)")

# ---- C: posture x hemisphere, per muscle ---------------------------------------
emm_C <- emmeans(mod, ~ posture | hemisphere * muscle, type = "response")
emm_C
pairs(emm_C, adjust = "BH")

emmip(mod, hemisphere ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "C: hemisphere x posture x muscle",
       y = "MEP amplitude (uV, back-transformed)")

# ---- D: condition x posture, per muscle -------------------------------------
emm_D <- emmeans(mod, ~ posture | condition * muscle, type = "response")
emm_D
pairs(emm_D, adjust = "BH")

emmip(mod, condition ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "D: condition x posture, per muscle",
       y = "MEP amplitude (uV, back-transformed)")