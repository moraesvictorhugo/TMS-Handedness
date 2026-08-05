# =============================================================================
# FIGURES -- MEP amplitude ~ hemisphere x state x posture x muscle
#
# Companion to the inference script. Standalone: refits (or loads) the same
# model, recomputes the contrast tables, and draws ONLY the figures that carry a
# reported finding.
#
# Rationale: every reported finding is an INTERACTION. Grouped bar charts force
# the reader to compare heights and visually hide crossings, so the strategy is:
#   (i)  interaction plots with connecting lines -> non-parallelism IS the effect
#   (ii) contrast plots on the ratio scale       -> plots exactly what was tested
#
# The y axis is always log10 because the model is additive on the log scale:
# equal vertical distances then correspond to equal multiplicative effects.
#
# FIGURE PLAN
#   Fig 1  posture x state x muscle : means + ratio-of-ratios   (primary result)
#   Fig 2  FPB hemisphere x state   : means + across-muscle RR  (secondary)
# =============================================================================

# =============================================================================
# 0. SETUP
# =============================================================================

library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(patchwork)

SAVE_FIGS <- TRUE
FIG_DIR   <- "figs"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

MOD_CACHE <- "cache/mod_full.rds"
dir.create("cache", showWarnings = FALSE)

options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# Asymptotic z tests, matching the inference script. Set explicitly rather than
# relying on the 3000-observation default, so the script is reproducible.
emm_options(lmerTest.limit = 0, pbkrtest.limit = 0)

theme_set(theme_classic(base_size = 9))

HEMI_COLS   <- c(right = "#2b6cb0", left        = "#c53030")
STATE_COLS  <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")

DODGE      <- position_dodge(width = 0.14)
DODGE_WIDE <- position_dodge(width = 0.50)
ANNOT_SIZE <- 2.6      # matched to base_size = 9

save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot,
           width = width, height = height, dpi = dpi)
    message("saved: ", file.path(FIG_DIR, name))
  }
  invisible(plot)
}

tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

add_ratio <- function(x) {
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

fmt_p <- function(p) format.pval(p, digits = 2, eps = 0.001)


# =============================================================================
# 1. DATA AND MODEL (identical to the inference script)
# =============================================================================

dat <- read_csv("data/results_reprocessed_all_trials_cleaned.csv",
                show_col_types = FALSE) |>
  filter(!is.na(MEP_amplitude), MEP_amplitude > 0) |>
  rename(state = type, posture = condition) |>
  mutate(
    log_mep    = log(MEP_amplitude),
    subject    = factor(subject),
    hemisphere = factor(hemisphere, levels = c("HD", "HE"),
                        labels = c("right", "left")),
    state      = factor(state, levels = c("R", "C"),
                        labels = c("rest", "contraction")),
    # N45 < 0 < P45: the x axis of every posture figure must be anatomical,
    # not alphabetical, or the reader sees a spurious zig-zag.
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

stopifnot(!any(is.na(dat$posture)))

FORM <- log_mep ~ hemisphere * state * posture * muscle +
  (1 + hemisphere * state + muscle + posture | subject)

if (file.exists(MOD_CACHE)) {
  mod <- readRDS(MOD_CACHE)
  stopifnot(nobs(mod) == nrow(dat))
  message("model loaded from cache: ", MOD_CACHE)
} else {
  mod <- lmer(FORM, data = dat, REML = TRUE,
              control = lmerControl(optimizer = "bobyqa",
                                    optCtrl = list(maxfun = 2e5)))
  saveRDS(mod, MOD_CACHE)
}


# =============================================================================
# 2. ESTIMATES TO BE PLOTTED
#
# Holm families are reproduced exactly as in the inference script: p-values
# printed on a figure must be the ones reported in the text.
# =============================================================================

# ---- Marginal means, back-transformed to μV (geometric means) ---------------
emm_sp <- emmeans(mod, ~ state * posture | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

emm_hs <- emmeans(mod, ~ hemisphere * state | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

# ---- Contrasts -------------------------------------------------------------
con_spm <- contrast(emmeans(mod, ~ posture | state * muscle),
                    method = "revpairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

int_spm <- contrast(emmeans(mod, ~ state * posture | muscle),
                    interaction = c("revpairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

int_hsm <- contrast(emmeans(mod, ~ hemisphere * state | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

# ---- Per-subject geometric means: the observed data behind the estimates ----
d_subj_sp <- dat |>
  group_by(subject, muscle, posture, state) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, state) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")


# =============================================================================
# 3. FIGURE 1 -- POSTURE x STATE x MUSCLE  (primary finding)
# =============================================================================

# -----------------------------------------------------------------------------
# 3a. Means. Posture on x, state as colour, faceted by muscle.
#     Panel-to-panel differences in the SHAPE of each coloured line are the
#     3-way interaction. The FPB panel is the point of the figure: the orange
#     (contraction) line is flat while the blue (rest) line rises steeply.
# -----------------------------------------------------------------------------
p_spm <- ggplot(emm_sp, aes(x = posture, y = mep,
                            colour = state, group = state)) +
  geom_line(data = d_subj_sp, aes(group = interaction(subject, state)),
            alpha = 0.15, linewidth = 0.35) +
  geom_point(data = d_subj_sp, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_log10() +
  scale_colour_manual(values = STATE_COLS, name = "State") +
  labs(x = "Wrist posture", y = "MEP amplitude (μV, back-transformed)",
       title    = "Postural modulation is abolished by voluntary contraction in FPB",
       subtitle = "Estimated marginal means (95% CI) over per-subject geometric means; non-parallel lines = interaction")

# -----------------------------------------------------------------------------
# 3b. The interaction itself, on the ratio-of-ratios scale.
#     Each point asks: is the contraction/rest effect the SAME in two postures?
#     RR = 1 (dashed) means yes. This is the quantity that was tested, so it is
#     the quantity that gets a Holm-corrected p-value printed on it.
# -----------------------------------------------------------------------------
d_int_spm <- int_spm |>
  mutate(pair  = factor(posture_revpairwise,
                        levels = c("0 - N45", "P45 - 0", "P45 - N45")),
         label = fmt_p(p_holm))

p_int_spm <- ggplot(d_int_spm, aes(x = ratio, y = pair, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.6) +
  geom_point(size = 2.8) +
  geom_text(aes(label = label), vjust = -1.1, size = ANNOT_SIZE,
            show.legend = FALSE) +
  facet_wrap(~ muscle) +
  scale_x_log10() +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (contraction / rest) between postures, log scale",
       y = "Posture pair",
       title    = "State x posture interaction per muscle",
       subtitle = "RR < 1 = contraction attenuates the postural effect; unadjusted 95% CI, Holm p over 9 contrasts")

# -----------------------------------------------------------------------------
# 3c. Combined manuscript figure
# -----------------------------------------------------------------------------
fig1 <- (p_spm / p_int_spm) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig1, "fig1_posture.png", width = 9, height = 7.6)


# =============================================================================
# 4. FIGURE 2 -- FPB HEMISPHERE x STATE  (secondary finding)
#
# IMPORTANT: no cell-wise hemispheric contrast survives Holm correction. The
# result is the CHANGE in asymmetry between states, not asymmetry in either
# state alone. Nothing in this figure is annotated with a cell-wise p-value,
# and no per-cell forest plot is drawn, so that the figure cannot be read as
# claiming more than was found.
# =============================================================================

# -----------------------------------------------------------------------------
# 4a. FPB means. The crossing of the two coloured lines IS the finding: the
#     left hemisphere is larger at rest, the right hemisphere during
#     contraction. Individual subject lines show how consistent the crossing is.
# -----------------------------------------------------------------------------
d_fpb      <- filter(emm_hs,    muscle == "FPB")
d_subj_fpb <- filter(d_subj_hs, muscle == "FPB")

rr_fpb   <- filter(int_hsm, muscle == "FPB")
rr_label <- sprintf("hemisphere x state: RR = %.2f [%.2f, %.2f], Holm p = %s",
                    rr_fpb$ratio, rr_fpb$ratio_lo, rr_fpb$ratio_hi,
                    fmt_p(rr_fpb$p_holm))

p_fpb <- ggplot(d_fpb, aes(x = state, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_fpb, aes(group = interaction(subject, hemisphere)),
            alpha = 0.18, linewidth = 0.4) +
  geom_point(data = d_subj_fpb, alpha = 0.25, size = 1.2, position = DODGE) +
  # Estimated marginal means: these CIs account for the random-effect
  # structure and are much wider than the raw SEM would suggest, because the
  # hemisphere effect is bounded by the 14 subjects, not by 9761 trials.
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 3, position = DODGE) +
  labs(x = "State", y = "MEP amplitude (μV, back-transformed)",
       title    = "FPB: hemispheric asymmetry reverses with muscle state",
       subtitle = rr_label) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere")

# -----------------------------------------------------------------------------
# 4b. Muscle-specificity of that reversal. Three points, one per muscle: only
#     FPB departs from 1. This replaces the 6-cell hemispheric forest plot,
#     which showed six intervals that all straddled 1 after correction and so
#     conveyed nothing.
# -----------------------------------------------------------------------------
p_int_hsm <- ggplot(int_hsm, aes(x = ratio, y = muscle, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.2) +
  geom_text(aes(label = fmt_p(p_holm)), vjust = -1.2, size = ANNOT_SIZE) +
  scale_x_log10() +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) contraction vs rest, log scale",
       y = "Muscle",
       title    = "The state-dependent reversal is specific to FPB",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, Holm p")

fig2 <- (p_fpb / p_int_hsm) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig2, "fig2_hemisphere.png", width = 6, height = 7.5)


# =============================================================================
# 5. SUPPLEMENTARY -- all posture contrasts
#
# Descriptive companion to Figure 1: the simple effects behind the interaction.
# Kept out of the main figures because the three pairwise contrasts per cell are
# linearly dependent (P45 - N45 = the sum of the other two) and therefore
# partly redundant.
# =============================================================================

p_con_spm <- ggplot(con_spm, aes(x = ratio, y = contrast, colour = state)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.6,
                position = DODGE_WIDE) +
  geom_point(size = 2.8, position = DODGE_WIDE) +
  facet_wrap(~ muscle) +
  scale_x_log10() +
  scale_colour_manual(values = STATE_COLS, name = "State") +
  labs(x = "MEP ratio between postures (log scale)", y = "Posture contrast",
       title    = "Posture contrasts within each state and muscle",
       subtitle = "Unadjusted 95% CI; p-values Holm-corrected across all 18 contrasts (see con_spm$p_holm)")

save_fig(p_con_spm, "figS1_posture_contrasts.png", width = 9, height = 3.8)