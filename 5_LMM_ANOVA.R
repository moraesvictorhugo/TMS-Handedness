# =============================================================================
# MEP amplitude ~ hemisphere x condition x posture x muscle
# Linear mixed-effects model on log scale. Model fitting + Type III ANOVA only.
# Post-hoc EMMs and contrasts are handled in a separate script.
# Design: 2 (hemisphere) x 2 (condition) x 3 (posture) x 3 (muscle), within-subject.
# 9761 trials, 14 participants.
# =============================================================================

# ---- Setup -----------------------------------------------------------------
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)      # p-values / Type III ANOVA for lmer
library(performance)   # check_model()
library(see)           # plotting backend for performance
library(car)           # Levene's test
library(effectsize)

# Force Satterthwaite df despite n > 3000 (slow, memory-heavy).
# Affects lmerTest's summary()/anova(); the post-hoc script sets its own
# emm_options(lmerTest.limit, pbkrtest.limit).
FULL_DF <- TRUE    # ->                                     FOI ALTERADO, CHECAR TODA ANÁLISE, ESSENCIAL PARA ETA SQUARE QUADRADO
                                                            # Com esta alteração, o correto é não reportar mais o X²
if (FULL_DF) {
  options(lmerTest.limit = 12000)
}

# Sum-to-zero coding -> interpretable Type III ANOVA
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# =============================================================================
# 1. DATA
# =============================================================================

dat_raw <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                    show_col_types = FALSE)

# Named `dat`, not `df`, to avoid masking stats::df()
dat <- dat_raw |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>   # log needs x > 0
  mutate(
    log_mep    = log(MEP_amplitude),   # right-skewed -> ~normal residuals
    subject    = factor(subject),
    # Level order defines the direction of every contrast in the post-hoc script
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    condition  = factor(condition, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

stopifnot(!any(is.na(dat$posture)))

# Cell counts (catch empty/unbalanced cells before fitting)
cat("\n-- Trial counts per cell --\n")
print(with(dat, table(muscle, hemisphere, condition)))
print(with(dat, table(muscle, posture, condition)))
cat(sprintf("\nn = %d trials from %d participants\n",
            nrow(dat), dplyr::n_distinct(dat$subject)))

# =============================================================================
# 2. MODEL
# =============================================================================

mod <- lmer(
  log_mep ~ hemisphere * condition * posture * muscle +
    (1 + hemisphere + condition + posture + muscle | subject),
  data    = dat,
  REML    = TRUE,
  control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
)

if (isSingular(mod)) {
  warning("SINGULAR FIT: random structure too rich for 14 subjects.", call. = FALSE)
}

# With contr.sum, the intercept is the grand mean and coefficients are deviations
# from it — don't interpret them directly; use the post-hoc contrast script.
# NOTE: with n > lmerTest.limit (3000), summary() reports z and anova() reports
# chi-square (asymptotic), not t/F, unless FULL_DF is TRUE above.
summary(mod, ddf = "Satterthwaite")

av3 <- anova(mod, type = 3, ddf = "Satterthwaite")

cat("\n-- Type III ANOVA --\n")
print(av3)

# =============================================================================
# 3. Effect Size
# =============================================================================

# Partial eta squared (95% CI); alternative = "two.sided" evita CI [x, 1]
eta <- eta_squared(av3, partial = TRUE, ci = 0.95,
                   alternative = "two.sided")

cat("\n-- Partial eta squared --\n")
print(eta)