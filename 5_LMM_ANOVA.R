# =============================================================================
# MEP amplitude ~ hemisphere x condition x posture x muscle
# Linear mixed-effects model on log scale, with post-hoc contrasts.
# Design: 2 (hemisphere) x 2 (condition) x 3 (posture) x 3 (muscle), within-subject.
# 9761 trials, 14 participants.
# =============================================================================

# ---- Setup -----------------------------------------------------------------
library(readr)
library(dplyr)
library(tibble)        # as_tibble() in tidy_emm()
library(lme4)
library(lmerTest)      # p-values for lmer
library(emmeans)       # EMMs + contrasts
library(performance)   # check_model()
library(see)           # plotting backend for performance
library(car)           # Levene's test

# Force Satterthwaite df despite n > 3000 (slow, memory-heavy)
FULL_DF <- FALSE

if (FULL_DF) {
  # emmeans ONLY. lmerTest's summary()/anova() read options("lmerTest.limit"),
  # which is separate — set it too if you want Satterthwaite in the omnibus table.
  emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000)
  options(lmerTest.limit = 12000)
}

# Sum-to-zero coding -> interpretable Type III ANOVA
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# ---- Helpers ---------------------------------------------------------------
# emmeans -> tibble, with CI columns standardized to lower/upper
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

# Back-transform log-scale contrast to multiplicative ratio (1.30 = +30%)
add_ratio <- function(x) {
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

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
    # Level order defines the direction of every contrast below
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
# from it — don't interpret them directly; use the contrasts in section 3.
# NOTE: with n = 9780 > lmerTest.limit (3000), summary() reports z and anova()
# reports chi-square (asymptotic), not t/F, unless FULL_DF is TRUE above.
summary(mod)

cat("\n-- Type III ANOVA --\n")
print(anova(mod, type = 3))

# =============================================================================
# 3b. POST-HOC: condition x posture x muscle
# Posture contrasts within each condition x muscle cell, averaged over hemisphere.
# =============================================================================

emm_spm <- emmeans(mod, ~ posture | condition * muscle)

# 3 posture contrasts x 2 conditions x 3 muscles = 18 contrasts.
# Holm applied manually across all 18: emmeans' adjust would treat each
# condition x muscle cell as its own family, which is too loose.
con_spm <- contrast(emm_spm, method = "revpairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

cat("\n-- Posture contrasts, within each condition x muscle cell --\n")
print(con_spm |>
        select(contrast, condition, muscle, estimate,
               ratio, ratio_lo, ratio_hi, p.value, p_holm),
      n = Inf)

# ---- Interaction: does the condition effect differ across postures? ---------
# Ratio of ratios on the log scale (1.00 = identical condition effect).
# 1 condition contrast x 3 posture contrasts x 3 muscles = 9 contrasts.
int_spm <- contrast(emmeans(mod, ~ condition * posture | muscle),
                    interaction = c("revpairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  mutate(p_holm          = p.adjust(p.value, method = "holm"),
         ratio_of_ratios = exp(estimate),
         rr_lo           = exp(lower),
         rr_hi           = exp(upper))

print(int_spm |>
        select(muscle, condition_revpairwise, posture_revpairwise,
               estimate, SE, z.ratio, ratio_of_ratios, rr_lo, rr_hi,
               p.value, p_holm),
      n = Inf)

# ---- Holm family sizes (report in Methods) ----------------------------------
cat("\n-- Holm family sizes --\n")
cat("  3a simple  (hemisphere) :", nrow(con_hsm), "\n")
cat("  3a interaction          :", nrow(int_hsm), "\n")
cat("  3b simple  (posture)    :", nrow(con_spm), "\n")
cat("  3b interaction          :", nrow(int_spm), "\n")