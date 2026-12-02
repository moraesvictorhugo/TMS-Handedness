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
# Question: Are there interhemispheric differences in each muscle, during rest
# and/or contraction?
# Averaged across postures
# BH correction: three families of two contrasts, one per muscle

emm_A <- emmeans(mod, ~ hemisphere | condition * muscle, type = "response")
summary(emm_A, adjust = "none")

summary(pairs(emm_A), adjust = "BH", by = "muscle")

emmip(mod, hemisphere ~ condition | muscle, CIs = TRUE, type = "response") +
  labs(title = "A: hemisphere x condition, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# --- A1: interaction contrast (ratio of ratios) -------------------------------
# Question: Is the interhemispheric difference in MEP amplitude modulated by the
# experimental condition (rest versus contraction) in each muscle?
# Averaged across postures
# BH correction: one family of three contrasts across all muscles

emm_A1 <- emmeans(mod, ~ hemisphere * condition | muscle)

RR_A1 <- contrast(
  emm_A1,
  interaction = c("pairwise", "revpairwise"))

summary(RR_A1, type = "response", by = NULL,
        infer = c(TRUE, TRUE), adjust = "none") |>
  as.data.frame() |>
  mutate(p.value.BH = p.adjust(p.value, method = "BH"))

# ---- B: posture x hemisphere, per muscle -------------------------------------
# Question: Does the amplitude of MEPs differ between postures in each
# hemisphere and muscle?
# Averaged across conditions
# BH correction: three families of six contrasts, one per muscle

emm_B <- emmeans(mod, ~ posture | hemisphere * muscle, type = "response")
summary(emm_B, adjust = "none")

summary(pairs(emm_B), adjust = "BH", by = "muscle")

# Question: Does the amplitude of MEPs differ between hemispheres for each
# posture and muscle?
# Averaged across conditions
# BH correction: three families of three contrasts, one per muscle

emm_B1 <- emmeans(mod, ~ hemisphere | posture * muscle, type = "response")
summary(emm_B1, adjust = "none")

summary(pairs(emm_B1), adjust = "BH", by = "muscle")

emmip(mod, hemisphere ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "B: posture x hemisphere, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# --- B2: interaction contrast (ratio of ratios) -------------------------------
# Question: Does the effect of wrist posture on MEP amplitude differ between the
# hemispheres for each muscle?
# Averaged across conditions
# BH correction: one family of nine contrasts across all muscles

emm_B2 <- emmeans(mod, ~ hemisphere * posture | muscle)

RR_B2 <- contrast(
  emm_B2,
  interaction = c("pairwise", "revpairwise"))

summary(RR_B2, type = "response", by = NULL,
        infer = c(TRUE, TRUE), adjust = "none") |>
  as.data.frame() |>
  mutate(p.value.BH = p.adjust(p.value, method = "BH"))

# ---- C: posture x hemisphere, per condition ----------------------------------
# Question: Does wrist posture affect MEP amplitude in each hemisphere and
# experimental condition?
# Averaged across muscles
# BH correction: two families of six contrasts, one per condition

emm_C <- emmeans(mod, ~ posture | condition * hemisphere, type = "response")
summary(emm_C, adjust = "none")

summary(pairs(emm_C), adjust = "BH", by = "condition")

emmip(mod, hemisphere ~ posture | condition, CIs = TRUE, type = "response") +
  labs(title = "C: posture x hemisphere, per condition",
       y = "MEP amplitude (uV, back-transformed)")

# --- C1: interaction contrast (ratio of ratios) -------------------------------
# Question: Does the effect of wrist posture on MEP amplitude differ between
# hemispheres in each experimental condition?
# Averaged across muscles
# BH correction: one family of six contrasts across both conditions

emm_C1 <- emmeans(mod, ~ posture * hemisphere | condition)

RR_C <- contrast(
  emm_C1,
  interaction = c("pairwise", "revpairwise"))

summary(RR_C, type = "response", by = NULL,
        infer = c(TRUE, TRUE), adjust = "none") |>
  as.data.frame() |>
  mutate(p.value.BH = p.adjust(p.value, method = "BH"))

# ---- D: posture x muscle, per hemisphere -------------------------------------
# Question: Does MEP amplitude differ between muscles for each wrist posture
# and hemisphere?
# Averaged across conditions
# BH correction: two families of nine contrasts, one per hemisphere

emm_D <- emmeans(mod, ~ muscle | posture * hemisphere, type = "response")
summary(emm_D, adjust = "none")

summary(pairs(emm_D), adjust = "BH", by = "hemisphere")

emmip(mod, posture ~ muscle | hemisphere, CIs = TRUE, type = "response") +
  labs(title = "D: posture x muscle, per hemisphere",
       y = "MEP amplitude (uV, back-transformed)")

# ---- E: condition x posture, per muscle --------------------------------------
# Question: Does wrist posture affect MEP amplitude in each experimental
# condition and muscle?
# Averaged across hemispheres
# BH correction: three families of six contrasts, one per muscle

emm_E <- emmeans(mod, ~ posture | condition * muscle, type = "response")
summary(emm_E, adjust = "none")

summary(pairs(emm_E), adjust = "BH", by = "muscle")

emmip(mod, condition ~ posture | muscle, CIs = TRUE, type = "response") +
  labs(title = "E: condition x posture, per muscle",
       y = "MEP amplitude (uV, back-transformed)")

# ---- F: hemisphere x condition, per posture ---------------------------------
# Question: Does MEP amplitude differ between rest and contraction for each
# hemisphere and wrist posture?
# Averaged across muscles
# BH correction: three families of two contrasts, one per posture

emm_F <- emmeans(mod, ~ condition | hemisphere * posture, type = "response")
summary(emm_F, adjust = "none")

summary(pairs(emm_F), adjust = "BH", by = "posture")

emmip(mod, hemisphere ~ condition | posture, CIs = TRUE, type = "response") +
  labs(title = "F: hemisphere x condition, per posture",
       y = "MEP amplitude (uV, back-transformed)")

# ---- G: hemisphere comparisons per condition and posture ---------------------
# Question: Does MEP amplitude differ between hemispheres within each
# condition-posture combination?
# Averaged across muscles
# BH correction: two families of 3 contrasts, one per condition

emm_G <- emmeans(mod, ~ hemisphere | condition * posture,
                 type = "response")

summary(emm_G, adjust = "none")

summary(pairs(emm_G), adjust = "BH", by = "condition")

emmip(mod, hemisphere ~ posture | condition,
      CIs = TRUE, type = "response") +
  labs(title = "G: hemisphere comparisons per condition and posture",
       y = "MEP amplitude (uV, back-transformed)")