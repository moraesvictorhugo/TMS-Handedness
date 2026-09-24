# =============================================================================
# FIGURES ONLY — MEP amplitude ~ hemisphere x condition x posture x muscle
# Fits the model and generates figures only.
# =============================================================================

library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)

# ---- Output settings ---------------------------------------------------------

SAVE_FIGS <- TRUE
FIG_DIR   <- "figs"

if (SAVE_FIGS) {
  dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
}

# ---- Global options ----------------------------------------------------------

options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

emm_options(
  lmerTest.limit = 12000,
  pbkrtest.limit = 12000,
  lmer.df = "satterthwaite"
)

# ---- Plot settings -----------------------------------------------------------

theme_set(theme_classic(base_size = 11))

HEMI_COLS <- c(
  right = "#2b6cb0",
  left  = "#c53030"
)

COND_COLS <- c(
  rest        = "#4c6ef5",
  contraction = "#e8590c"
)

MUSCLE_LEVELS  <- c("FCR", "ECR", "FPB")
POSTURE_LEVELS <- c("N45", "0", "P45")

POSTURE_LABS <- c(
  N45   = "\u221245\u00b0",
  `0`   = "0\u00b0",
  P45   = "+45\u00b0"
)

DODGE      <- position_dodge(width = 0.14)
ANNOT_SIZE <- 2.5

AXIS_MEP <- "MEP amplitude (μV, back-transformed)"
SUB_EMM  <- "Estimated marginal means (95% CI) over per-subject geometric means"

# ---- Plot helpers ------------------------------------------------------------

scale_y_mep <- function() {
  scale_y_log10(
    labels = scales::comma,
    expand = expansion(mult = c(0.05, 0.12))
  )
}

save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)

  if (SAVE_FIGS) {
    ggsave(
      filename = file.path(FIG_DIR, name),
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )

    message("Saved: ", file.path(FIG_DIR, name))
  }

  invisible(plot)
}

# Convert emmeans output to a tibble with standardized CI column names
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

# Back-transform estimated marginal means and confidence intervals
add_mep <- function(x) {
  x |>
    mutate(
      mep = exp(emmean),
      lo  = exp(lower),
      hi  = exp(upper)
    )
}

# Apply the predefined posture order
set_posture <- function(x) {
  x |>
    mutate(posture = factor(posture, levels = POSTURE_LEVELS))
}

# =============================================================================
# DATA AND MODEL
# =============================================================================

# Import and prepare the dataset
dat <- read_csv(
  "data/results_reprocessed_all_trials_cleaned.csv",
  show_col_types = FALSE
) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(
      hemisphere,
      levels = c("HD", "HE"),
      labels = c("right", "left")
    ),
    condition = factor(
      condition,
      levels = c("R", "C"),
      labels = c("rest", "contraction")
    ),
    posture = factor(posture, levels = POSTURE_LEVELS),
    muscle  = factor(muscle, levels = MUSCLE_LEVELS)
  )

# Fit the mixed-effects model
mod <- lmer(
  log_mep ~ hemisphere * condition * posture * muscle +
    (1 + hemisphere + condition + posture + muscle | subject),
  data = dat,
  REML = TRUE,
  control = lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 2e5)
  )
)

# =============================================================================
# FIGURE 4 — HEMISPHERE × CONDITION, PER MUSCLE
# =============================================================================

# Estimated marginal means by hemisphere, condition, and muscle
emm_hs <- emmeans(mod, ~ hemisphere * condition | muscle) |>
  tidy_emm() |>
  add_mep()

# Per-subject geometric means for background trajectories
d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

p_hs <- ggplot(
  emm_hs,
  aes(
    x = condition,
    y = mep,
    colour = hemisphere,
    group = hemisphere
  )
) +
  geom_line(
    data = d_subj_hs,
    aes(group = interaction(subject, hemisphere)),
    alpha = 0.15,
    linewidth = 0.35,
    position = DODGE
  ) +
  geom_point(
    data = d_subj_hs,
    alpha = 0.18,
    size = 1,
    position = DODGE
  ) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.08,
    linewidth = 0.7,
    position = DODGE
  ) +
  geom_point(size = 2.8, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(
    x = "Condition",
    y = AXIS_MEP,
    title = "Hemispheric asymmetry by condition, per muscle",
    subtitle = SUB_EMM
  )

save_fig(
  p_hs,
  "fig4_hemisphere_condition_muscles.png",
  width = 9,
  height = 5
)
# =============================================================================
# FIGURE 5 — HEMISPHERE × POSTURE, FACETED BY CONDITION
# =============================================================================

# Estimated marginal means averaged equally across muscles
emm_hpc <- emmeans(
  mod,
  ~ hemisphere * posture * condition,
  weights = "equal"
) |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

# Per-subject geometric means, averaged equally across muscles
d_subj_hpc <- dat |>
  group_by(subject, muscle, hemisphere, condition, posture) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, hemisphere, condition, posture) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

p_hpc <- ggplot(
  emm_hpc,
  aes(
    x = posture,
    y = mep,
    colour = hemisphere,
    group = hemisphere
  )
) +
  geom_line(
    data = d_subj_hpc,
    aes(group = interaction(subject, hemisphere)),
    alpha = 0.15,
    linewidth = 0.35,
    position = DODGE
  ) +
  geom_point(
    data = d_subj_hpc,
    alpha = 0.18,
    size = 1,
    position = DODGE
  ) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.08,
    linewidth = 0.7,
    position = DODGE
  ) +
  geom_point(size = 2.8, position = DODGE) +
  facet_wrap(~ condition) +
  scale_x_discrete(labels = POSTURE_LABS) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(
    x = "Wrist posture",
    y = AXIS_MEP,
    title = "Hemispheric asymmetry by wrist posture",
    subtitle = paste(SUB_EMM, "; averaged equally across muscles")
  )

save_fig(
  p_hpc,
  "fig_hemisphere_posture_condition.png",
  width = 8,
  height = 5
)

# =============================================================================
# FIGURE 6 — HEMISPHERE × CONDITION, PER POSTURE
# =============================================================================

# Estimated marginal means averaged equally across muscles
emm_hc <- emmeans(
  mod,
  ~ hemisphere * condition * posture,
  weights = "equal"
) |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

# Per-subject geometric means averaged across muscles
d_subj_hc <- dat |>
  group_by(subject, posture, hemisphere, condition, muscle) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, posture, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

p_hc <- ggplot(
  emm_hc,
  aes(
    x = condition,
    y = mep,
    colour = hemisphere,
    group = hemisphere
  )
) +
  geom_line(
    data = d_subj_hc,
    aes(group = interaction(subject, hemisphere)),
    alpha = 0.15,
    linewidth = 0.35,
    position = DODGE
  ) +
  geom_point(
    data = d_subj_hc,
    alpha = 0.18,
    size = 1,
    position = DODGE
  ) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.08,
    linewidth = 0.7,
    position = DODGE
  ) +
  geom_point(size = 2.8, position = DODGE) +
  facet_wrap(
    ~ posture,
    labeller = labeller(posture = POSTURE_LABS)
  ) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(
    x = "Condition",
    y = AXIS_MEP,
    title = "Hemispheric asymmetry by condition, per posture",
    subtitle = SUB_EMM
  )

save_fig(
  p_hc,
  "fig6_hemisphere_condition_posture.png",
  width = 7.5,
  height = 5
)

# =============================================================================
# FIGURE 8 — HEMISPHERE × POSTURE, PER MUSCLE
# =============================================================================

# Estimated marginal means averaged equally across conditions
emm_hp <- emmeans(
  mod,
  ~ hemisphere * posture * muscle,
  weights = "equal"
) |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

# Per-subject geometric means averaged across conditions
d_subj_hp <- dat |>
  group_by(subject, muscle, posture, hemisphere, condition) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, hemisphere) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

p_hp <- ggplot(
  emm_hp,
  aes(
    x = posture,
    y = mep,
    colour = hemisphere,
    group = hemisphere
  )
) +
  geom_line(
    data = d_subj_hp,
    aes(group = interaction(subject, hemisphere)),
    alpha = 0.15,
    linewidth = 0.35,
    position = DODGE
  ) +
  geom_point(
    data = d_subj_hp,
    alpha = 0.18,
    size = 1,
    position = DODGE
  ) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.08,
    linewidth = 0.7,
    position = DODGE
  ) +
  geom_point(size = 2.8, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_x_discrete(labels = POSTURE_LABS) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(
    x = "Posture",
    y = AXIS_MEP,
    title = "Hemispheric asymmetry by posture, per muscle",
    subtitle = SUB_EMM
  )

save_fig(
  p_hp,
  "fig8_hemisphere_posture_muscle.png",
  width = 9,
  height = 5
)

# =============================================================================
# FIGURE 9 — CONDITION × POSTURE, PER MUSCLE
# =============================================================================

# Estimated marginal means averaged equally across hemispheres
emm_cp <- emmeans(
  mod,
  ~ condition * posture * muscle,
  weights = "equal"
) |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

# Per-subject geometric means averaged across hemispheres
d_subj_cp <- dat |>
  group_by(subject, muscle, posture, condition, hemisphere) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

p_cp <- ggplot(
  emm_cp,
  aes(
    x = posture,
    y = mep,
    colour = condition,
    group = condition
  )
) +
  geom_line(
    data = d_subj_cp,
    aes(group = interaction(subject, condition)),
    alpha = 0.15,
    linewidth = 0.35,
    position = DODGE
  ) +
  geom_point(
    data = d_subj_cp,
    alpha = 0.18,
    size = 1,
    position = DODGE
  ) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.08,
    linewidth = 0.7,
    position = DODGE
  ) +
  geom_point(size = 2.8, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_x_discrete(labels = POSTURE_LABS) +
  scale_y_mep() +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  labs(
    x = "Wrist posture",
    y = AXIS_MEP,
    title = "Postural modulation is abolished by voluntary contraction in FPB",
    subtitle = paste(SUB_EMM)
  )

save_fig(
  p_cp,
  "fig9_condition_posture_muscle.png",
  width = 9,
  height = 5
)