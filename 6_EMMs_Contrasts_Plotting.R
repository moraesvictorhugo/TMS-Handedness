# =============================================================================
# FIGURES — MEP amplitude ~ hemisphere x condition x posture x muscle
# Standalone: fits the model and plots figures tied to reported findings.
#
# Layout:
#   0. Setup (packages, options, palettes, helpers, shared constants)
#   1. Data and model
#   A. Hemisphere x condition, per muscle
#   B. Hemisphere x condition x posture
#   C. Hemisphere x posture x muscle
#   D. Condition x posture, per muscle
# =============================================================================

# -----------------------------------------------------------------------------
# 0.1 PACKAGES
# -----------------------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(scales)
library(patchwork)
library(knitr)

# -----------------------------------------------------------------------------
# 0.2 OUTPUT SWITCHES
# When TRUE, figures/tables are written to disk (dirs created on demand).
# -----------------------------------------------------------------------------

SAVE_FIGS   <- FALSE
FIG_DIR     <- "figs"
SAVE_TABLES <- FALSE
TABLE_DIR   <- "tables"

if (SAVE_FIGS)   dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
if (SAVE_TABLES) dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 0.3 GLOBAL OPTIONS
# Sum-to-zero contrasts (Type III style effects) and no scientific notation.
#
# Satterthwaite df (finite), matching the inference script: n = 9780 exceeds the
# emmeans default limit (3000), so the limits are raised to keep t/F tests with
# finite df (required for eta squared) instead of falling back to asymptotic
# z / chi-square tests.
# -----------------------------------------------------------------------------

options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000,
            lmer.df = "satterthwaite")

# -----------------------------------------------------------------------------
# 0.4 PLOT DEFAULTS, PALETTES AND SHARED GEOM SETTINGS
# Fixed palettes so each factor level keeps the same colour across all figures.
# -----------------------------------------------------------------------------

theme_set(theme_classic(base_size = 11))

HEMI_COLS    <- c(right = "#2b6cb0", left        = "#c53030")
COND_COLS    <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS  <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")
POSTURE_COLS <- c(N45   = "#5f3dc4", `0`         = "#1098ad", P45 = "#e8590c")

MUSCLE_LEVELS <- names(MUSCLE_COLS)

DODGE      <- position_dodge(width = 0.14)
DODGE_WIDE <- position_dodge(width = 0.50)
ANNOT_SIZE <- 2.5

# Y axis shared by every EMM panel (log scale, headroom for the annotations)
scale_y_mep <- function() {
  scale_y_log10(labels = scales::comma,
                expand = expansion(mult = c(0.05, 0.12)))
}

# X axis shared by every forest panel (ratios on the log scale)
scale_x_ratio <- function(mult = 0.12) {
  scale_x_log10(labels = scales::comma,
                expand = expansion(mult = c(mult, mult)))
}

AXIS_MEP <- "MEP amplitude (μV, back-transformed)"
SUB_EMM  <- "Estimated marginal means (95% CI) over per-subject geometric means"

# -----------------------------------------------------------------------------
# 0.5 SHARED FACTOR LEVELS AND DISPLAY LABELS
# Single source of truth: every axis, facet and table below reads from these,
# so panels never disagree typographically.
# -----------------------------------------------------------------------------

# Canonical posture order; display labels use a true minus sign (U+2212).
POSTURE_LEVELS <- c("N45", "0", "P45")
POSTURE_LABS   <- c(N45 = "\u221245\u00b0", `0` = "0\u00b0", P45 = "+45\u00b0")

# Builds display labels for posture-contrast levels ("N45 - 0" -> "-45° vs 0°").
# "vs" is used instead of a minus sign because "+45" already carries a sign,
# which would make "0° - +45°" ambiguous.
make_pair_labs <- function(levels) {
  setNames(
    vapply(strsplit(levels, " - ", fixed = TRUE),
           function(p) paste(POSTURE_LABS[p], collapse = " vs "),
           character(1)),
    levels
  )
}

# Posture-contrast levels as emmeans names them, for each direction used below.
PAIR_LEVELS     <- c("N45 - 0", "N45 - P45", "0 - P45")   # method = "pairwise"
PAIR_LEVELS_REV <- c("0 - N45", "P45 - 0", "P45 - N45")   # method = "revpairwise"
PAIR_LABS       <- make_pair_labs(PAIR_LEVELS)
PAIR_LABS_REV   <- make_pair_labs(PAIR_LEVELS_REV)

# -----------------------------------------------------------------------------
# 0.6 HELPERS — OUTPUT
# -----------------------------------------------------------------------------

# Prints a data frame as a markdown table and optionally saves it to TABLE_DIR
save_table <- function(df, name, caption = NULL, digits = 2) {
  tbl <- kable(df, format = "markdown", digits = digits, caption = caption)
  print(tbl)
  if (SAVE_TABLES) {
    path <- file.path(TABLE_DIR, name)
    writeLines(tbl, path)
    message("saved: ", path)
  }
  invisible(tbl)
}

# Prints a ggplot object and optionally exports it at print resolution
save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot, width = width, height = height, dpi = dpi)
    message("saved: ", file.path(FIG_DIR, name))
  }
  invisible(plot)
}

# -----------------------------------------------------------------------------
# 0.7 HELPERS — ESTIMATES AND FORMATTING
# -----------------------------------------------------------------------------

# Converts an emmeans object to a tidy tibble with CIs/p-values, standardizing
# CI column names (t-based or asymptotic) to lower/upper
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

# Back-transforms log-scale estimates/CIs into multiplicative ratios
add_ratio <- function(x) {
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

# Back-transforms EMMs on the log scale into uV, with CI bounds
add_mep <- function(x) {
  x |> mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))
}

# Restores the canonical posture order after emmeans drops it
set_posture <- function(x) {
  x |> mutate(posture = factor(posture, levels = POSTURE_LEVELS))
}

# Direction/magnitude annotations for a ratio column (used for right/left ratios)
add_direction <- function(x, hi_lab = "right > left", lo_lab = "left > right") {
  x |> mutate(
    pct_change = (ratio - 1) * 100,
    direction  = ifelse(ratio > 1, hi_lab, lo_lab),
    pct_larger = ifelse(ratio > 1, (ratio - 1) * 100, (1 / ratio - 1) * 100)
  )
}

# Formats a [lower, upper] pair as a single "lo – hi" string for compact tables
fmt_ci <- function(lo, hi, digits = 2) {
  sprintf("%.*f – %.*f", digits, lo, digits, hi)
}

# Formats p-values, collapsing anything below 0.001 to "<0.001"
fmt_p <- function(p) format.pval(p, digits = 2, eps = 0.001)

# Standard forest-panel annotation: "RR = x.xx, p = ..."
lab_rr <- function(ratio, p) sprintf("RR = %.2f, p = %s", ratio, fmt_p(p))

# -----------------------------------------------------------------------------
# 0.8 HELPERS — ANNOTATION PLACEMENT AND SANITY CHECKS
# -----------------------------------------------------------------------------

# Places the per-cell ratio label above the tallest CI of each cell. `keys` are
# the grouping columns shared by the contrast table and the EMM table.
annot_ratio <- function(contrast_df, emm_df, keys, prefix = "R/L") {
  contrast_df |>
    left_join(
      emm_df |>
        group_by(across(all_of(keys))) |>
        summarise(y = max(hi), .groups = "drop"),
      by = keys
    ) |>
    mutate(label = sprintf("%s = %.2f", prefix, ratio))
}

# Sanity check: each RR must equal the ratio of the two corresponding per-cell
# ratios. A mismatch means the contrast labels are misaligned with the emmeans
# output, which would flip the interpretation.
check_rr <- function(int_df, simple_df, pair_col) {
  int_df |>
    transmute(muscle,
              pair = as.character({{ pair_col }}),
              p1   = sub(" - .*", "", pair),
              p2   = sub(".* - ", "", pair),
              rr   = ratio) |>
    left_join(simple_df |> transmute(muscle, p1 = as.character(posture), r1 = ratio),
              by = c("muscle", "p1")) |>
    left_join(simple_df |> transmute(muscle, p2 = as.character(posture), r2 = ratio),
              by = c("muscle", "p2")) |>
    mutate(rr_expected = r1 / r2,
           ok = abs(log(rr) - log(rr_expected)) < 1e-6)
}

# Warns (and prints the offending rows) when a sanity check fails
report_check <- function(chk, what) {
  if (!all(chk$ok)) {
    warning(what, " labels are misaligned; inspect the check table before reporting.")
    print(filter(chk, !ok))
  }
  invisible(chk)
}

# =============================================================================
# 1. DATA AND MODEL
# =============================================================================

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

mod <- lmer(log_mep ~ hemisphere * condition * posture * muscle +
              (1 + hemisphere + condition + posture + muscle | subject),
            data = dat, REML = TRUE,
            control = lmerControl(optimizer = "bobyqa",
                                  optCtrl = list(maxfun = 2e5)))

# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS A — HEMISPHERE x CONDITION, per muscle                       ##
# ##                                                                         ##
# #############################################################################

# -----------------------------------------------------------------------------
# A.1 ESTIMATED MARGINAL MEANS
# Hemisphere x condition, per muscle (back-transformed to uV)
# -----------------------------------------------------------------------------

emm_hs <- emmeans(mod, ~ hemisphere * condition | muscle) |>
  tidy_emm() |>
  add_mep()

tab_emm_hs <- emm_hs |>
  transmute(
    Muscle     = muscle,
    Hemisphere = hemisphere,
    Condition  = condition,
    `MEP (uV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Muscle, Hemisphere, Condition)

save_table(tab_emm_hs, "table1_emm_hemisphere_condition.md",
           caption = "Estimated marginal means: hemisphere x condition, per muscle")

# -----------------------------------------------------------------------------
# A.1b AUXILIARY DATA FOR PLOTS
# Per-subject geometric means (observed data behind the estimates)
# -----------------------------------------------------------------------------

d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

# -----------------------------------------------------------------------------
# A.2 HEMISPHERIC EFFECT PER CELL
# Hemisphere within each condition, per muscle; Holm across the 2 conditions
# within each muscle. Levels are c("right", "left"), so "pairwise" yields
# right - left, i.e. the ratio right/left after back-transformation.
# -----------------------------------------------------------------------------

simple_hs <- contrast(emmeans(mod, ~ hemisphere | condition * muscle),
                      method = "pairwise",
                      adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  add_direction()

tab_simple_hs <- simple_hs |>
  transmute(
    Muscle        = muscle,
    Condition     = condition,
    `Ratio (R/L)` = round(ratio, 2),
    `95% CI`      = fmt_ci(ratio_lo, ratio_hi),
    Direction     = direction,
    `% larger`    = sprintf("%.1f%%", pct_larger),
    p             = fmt_p(p.value),
    `Holm p`      = fmt_p(p_holm)
  ) |>
  arrange(Muscle, Condition)

save_table(tab_simple_hs, "table6_simple_effects_hemisphere.md",
           caption = paste("Simple effects of hemisphere within each condition,",
                           "per muscle (ratio right/left)"))

# -----------------------------------------------------------------------------
# A.3 DOES THE HEMISPHERIC EFFECT CHANGE WITH CONDITION?
# Ratio of ratios per muscle; Holm across the 3 muscles.
# -----------------------------------------------------------------------------

int_hsm <- contrast(emmeans(mod, ~ hemisphere * condition | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

tab_int_hsm <- int_hsm |>
  transmute(
    Muscle   = muscle,
    RR       = round(ratio, 2),
    `95% CI` = fmt_ci(ratio_lo, ratio_hi),
    p        = fmt_p(p.value),
    `Holm p` = fmt_p(p_holm)
  ) |>
  arrange(Muscle)

save_table(tab_int_hsm, "table5_interaction_hemisphere_condition.md",
           caption = paste("Hemisphere x condition interaction (ratio of ratios),",
                           "per muscle; Holm-adjusted across 3 contrasts"))

# -----------------------------------------------------------------------------
# A.4 FIGURE PANELS
# Panel A (all muscles) and panel A' (FPB focus) share the same construction:
# per-subject geometric means underneath, EMMs with 95% CI on top, log y axis.
# The right/left ratio is annotated per cell because the large main effect of
# condition compresses the vertical distance between the two hemispheres.
# Panel B is the inferential counterpart — ratio of ratios per muscle, showing
# the condition-dependent reversal is specific to FPB. It is reused by both
# figures below.
# -----------------------------------------------------------------------------

ann_hs <- annot_ratio(simple_hs, emm_hs, c("muscle", "condition"))

p_hs <- ggplot(emm_hs, aes(x = condition, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_hs, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35, position = DODGE) +
  geom_point(data = d_subj_hs, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 2.8, position = DODGE) +
  geom_text(data = ann_hs, aes(x = condition, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.8, size = ANNOT_SIZE,
            fontface = "bold") +
  facet_wrap(~ muscle) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Condition", y = AXIS_MEP,
       title    = "Hemispheric asymmetry by condition, per muscle",
       subtitle = SUB_EMM)

p_int_hsm <- ggplot(int_hsm, aes(x = ratio, y = muscle, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.2) +
  geom_text(aes(label = lab_rr(ratio, p_holm)),
            vjust = -1.2, size = ANNOT_SIZE) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(MUSCLE_LEVELS)) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) contraction vs rest, log scale",
       y = "Muscle",
       title    = "The condition-dependent reversal is specific to FPB",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, Holm p")

# --- Figure: all three muscles (panel A) + interaction forest (panel B)
fig_hs_all <- (p_hs / p_int_hsm) +
  plot_layout(heights = c(2, 1.2)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hs_all, "fig4_hemisphere_condition_muscles.png", width = 9, height = 8)

# --- Figure: FPB focus (panel A) + the same interaction forest (panel B)
d_fpb      <- filter(emm_hs,    muscle == "FPB")
d_subj_fpb <- filter(d_subj_hs, muscle == "FPB")
ann_fpb    <- filter(ann_hs,    muscle == "FPB")

rr_fpb   <- filter(int_hsm, muscle == "FPB")
rr_label <- sprintf("hemisphere x condition: RR = %.2f [%.2f, %.2f], Holm p = %s",
                    rr_fpb$ratio, rr_fpb$ratio_lo, rr_fpb$ratio_hi,
                    fmt_p(rr_fpb$p_holm))

p_fpb <- ggplot(d_fpb, aes(x = condition, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_fpb, aes(group = interaction(subject, hemisphere)),
            alpha = 0.18, linewidth = 0.4, position = DODGE) +
  geom_point(data = d_subj_fpb, alpha = 0.25, size = 1.2, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 3, position = DODGE) +
  geom_text(data = ann_fpb, aes(x = condition, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.8, size = ANNOT_SIZE,
            fontface = "bold") +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Condition", y = AXIS_MEP,
       title    = "FPB: hemispheric asymmetry reverses with muscle condition",
       subtitle = rr_label)

fig_hs_fpb <- (p_fpb / p_int_hsm) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hs_fpb, "fig4_hemisphere_condition_muscle.png", width = 6, height = 7.5)

# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS B — HEMISPHERE x CONDITION x POSTURE                         ##
# ##                                                                         ##
# #############################################################################

# Shared reference grid: every contrast below is derived from this object, so
# the weighting scheme is guaranteed identical across all tables.
emm_hcp <- emmeans(mod, ~ hemisphere * condition * posture, weights = "equal")

# -----------------------------------------------------------------------------
# B.1 ESTIMATED MARGINAL MEANS
# Hemisphere x condition, per posture (back-transformed to uV).
# Descriptive anchor: gives the absolute scale the ratios below are built on.
# -----------------------------------------------------------------------------

emm_hc <- emm_hcp |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

tab_emm_hc <- emm_hc |>
  transmute(
    Posture    = POSTURE_LABS[as.character(posture)],
    Hemisphere = hemisphere,
    Condition  = condition,
    `MEP (uV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Posture, Hemisphere, Condition)

save_table(tab_emm_hc, "table7_emm_hemisphere_condition_posture.md",
           caption = "Estimated marginal means: hemisphere x condition, per posture")

# -----------------------------------------------------------------------------
# B.1b AUXILIARY DATA FOR PLOTS
# Per-subject geometric means, computed in two steps (within muscle, then
# unweighted across muscles) so the observed points match the equal-weighting
# of emm_hcp instead of being dominated by muscles with more trials.
# -----------------------------------------------------------------------------

d_subj_hc <- dat |>
  group_by(subject, posture, hemisphere, condition, muscle) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, posture, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

# -----------------------------------------------------------------------------
# B.2 HEMISPHERIC EFFECT PER CELL
# Right vs. left within each condition x posture combination. Levels are
# c("right", "left"), so "pairwise" yields right - left, i.e. the ratio
# right/left after back-transformation.
#
# Between-subject variance does NOT cancel here (df2 ~ 13), so these CIs are
# wide by construction. Reported to show the DIRECTION of lateralisation, not
# as the inferential basis for the hypothesis. Holm across the 2 conditions
# within each posture.
# -----------------------------------------------------------------------------

simple_hc <- contrast(emm_hcp,
                      method = "pairwise",
                      by     = c("condition", "posture"),
                      adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(posture) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  add_direction() |>
  set_posture()

tab_simple_hc <- simple_hc |>
  transmute(
    Posture       = POSTURE_LABS[as.character(posture)],
    Condition     = condition,
    `Ratio (R/L)` = round(ratio, 2),
    `95% CI`      = fmt_ci(ratio_lo, ratio_hi),
    Direction     = direction,
    `% larger`    = sprintf("%.1f%%", pct_larger),
    p             = fmt_p(p.value),
    `Holm p`      = fmt_p(p_holm)
  ) |>
  arrange(Posture, Condition)

save_table(tab_simple_hc, "table8_hemispheric_effect_per_cell.md",
           caption = paste("Hemispheric effect (ratio right/left) within each condition",
                           "and posture; Holm-adjusted across the 2 conditions within",
                           "each posture. Descriptive: wide CIs reflect",
                           "between-subject variance that cancels in Table 9"))

# -----------------------------------------------------------------------------
# B.3 DOES THE HEMISPHERIC EFFECT CHANGE WITH CONDITION?
# Ratio of ratios within each posture:
#     RR = (right/left)_contraction / (right/left)_rest
# A within-subject difference of differences, so between-subject variance
# cancels (df2 ~ 9639) and CIs are narrow. Holm across the 3 postures.
# -----------------------------------------------------------------------------

int_hc <- contrast(emm_hcp,
                   interaction = c("pairwise", "revpairwise"),
                   by          = "posture",
                   adjust      = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  set_posture()

tab_int_hc <- int_hc |>
  transmute(
    Posture  = POSTURE_LABS[as.character(posture)],
    RR       = round(ratio, 2),
    `95% CI` = fmt_ci(ratio_lo, ratio_hi),
    p        = fmt_p(p.value),
    `Holm p` = fmt_p(p_holm)
  ) |>
  arrange(Posture)

save_table(tab_int_hc, "table9_hemisphere_by_condition_within_posture.md",
           caption = paste("Hemisphere x condition interaction within each posture:",
                           "ratio of ratios (contraction vs. rest of the right/left",
                           "ratio); Holm-adjusted across the 3 postures"))

# -----------------------------------------------------------------------------
# B.4 FIGURE — panel A (EMMs per posture) + panel B (interaction forest)
# Panel A: per-subject geometric means underneath, EMMs with 95% CI on top, y on
# the log scale, shared across facets so the change in hemispheric separation is
# comparable between postures. The right/left ratio is annotated per cell
# because the large main effect of condition compresses the vertical distance
# between the two hemispheres.
# Panel B: the inferential counterpart, a within-subject difference of
# differences, so its CIs are much narrower than the per-cell ratios in A.
# -----------------------------------------------------------------------------

ann_hc <- annot_ratio(simple_hc, emm_hc, c("posture", "condition"))

p_hc <- ggplot(emm_hc, aes(x = condition, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_hc, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35, position = DODGE) +
  geom_point(data = d_subj_hc, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 2.8, position = DODGE) +
  geom_text(data = ann_hc, aes(x = condition, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.8, size = ANNOT_SIZE,
            fontface = "bold") +
  facet_wrap(~ posture, labeller = labeller(posture = POSTURE_LABS)) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Condition", y = AXIS_MEP,
       title    = "Hemispheric asymmetry by condition, per posture",
       subtitle = SUB_EMM)

p_int_hc <- ggplot(int_hc, aes(x = ratio, y = posture, colour = posture)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.2) +
  geom_text(aes(label = lab_rr(ratio, p_holm)),
            vjust = -1.2, size = ANNOT_SIZE) +
  scale_x_ratio(0.08) +
  scale_y_discrete(limits = rev(POSTURE_LEVELS), labels = POSTURE_LABS) +
  scale_colour_manual(values = POSTURE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) contraction vs rest, log scale",
       y = "Posture",
       title    = "Condition-dependent shift in lateralisation, per posture",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, Holm p")

fig_hc <- (p_hc / p_int_hc) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hc, "fig6_hemisphere_condition_posture.png", width = 7.5, height = 8)

# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS C — HEMISPHERE x POSTURE x MUSCLE                            ##
# ##                                                                         ##
# #############################################################################

# Shared reference grid: averaged over condition with equal weights, so every
# contrast below rests on the same weighting scheme.
emm_hpm <- emmeans(mod, ~ hemisphere * posture * muscle, weights = "equal")

# -----------------------------------------------------------------------------
# C.1 ESTIMATED MARGINAL MEANS
# Hemisphere x posture, per muscle (back-transformed to uV). Descriptive anchor.
# -----------------------------------------------------------------------------

emm_hp <- emm_hpm |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

tab_emm_hp <- emm_hp |>
  transmute(
    Muscle     = muscle,
    Posture    = POSTURE_LABS[as.character(posture)],
    Hemisphere = hemisphere,
    `MEP (uV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Muscle, Posture, Hemisphere)

save_table(tab_emm_hp, "table10_emm_hemisphere_posture_muscle.md",
           caption = "Estimated marginal means: hemisphere x posture, per muscle")

# -----------------------------------------------------------------------------
# C.1b AUXILIARY DATA FOR PLOTS
# Per-subject geometric means, computed within condition then averaged
# unweighted across conditions to match the equal-weighting of emm_hpm.
# -----------------------------------------------------------------------------

d_subj_hp <- dat |>
  group_by(subject, muscle, posture, hemisphere, condition) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, hemisphere) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

# -----------------------------------------------------------------------------
# C.2 HEMISPHERIC EFFECT PER CELL
# Right vs. left within each posture x muscle. Levels are c("right", "left"),
# so "pairwise" yields right - left, i.e. the ratio right/left back-transformed.
# Between-subject variance does NOT cancel here, so CIs are wide by
# construction: reported for DIRECTION of lateralisation. Holm across the 3
# postures within each muscle.
# -----------------------------------------------------------------------------

simple_hp <- contrast(emm_hpm,
                      method = "pairwise",
                      by     = c("posture", "muscle"),
                      adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  add_direction() |>
  set_posture()

tab_simple_hp <- simple_hp |>
  transmute(
    Muscle        = muscle,
    Posture       = POSTURE_LABS[as.character(posture)],
    `Ratio (R/L)` = round(ratio, 2),
    `95% CI`      = fmt_ci(ratio_lo, ratio_hi),
    Direction     = direction,
    `% larger`    = sprintf("%.1f%%", pct_larger),
    p             = fmt_p(p.value),
    `Holm p`      = fmt_p(p_holm)
  ) |>
  arrange(Muscle, Posture)

save_table(tab_simple_hp, "table11_hemispheric_effect_per_posture_muscle.md",
           caption = paste("Hemispheric effect (ratio right/left) within each posture",
                           "and muscle; Holm-adjusted across the 3 postures within each",
                           "muscle. Descriptive: wide CIs reflect between-subject",
                           "variance that cancels in Table 12"))

# -----------------------------------------------------------------------------
# C.3 DOES THE HEMISPHERIC EFFECT CHANGE WITH POSTURE?
# Ratio of ratios within each muscle:
#     RR = (right/left)_posture_i / (right/left)_posture_j
# A within-subject difference of differences, so between-subject variance
# cancels and CIs are narrow. Posture has 3 levels -> 3 pairwise comparisons
# per muscle; Holm across the 3 contrasts within each muscle.
# -----------------------------------------------------------------------------

int_hp <- contrast(emm_hpm,
                   interaction = c("pairwise", "pairwise"),
                   by          = "muscle",
                   adjust      = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  mutate(posture_pair = factor(posture_pairwise, levels = PAIR_LEVELS))

chk_hp <- check_rr(int_hp, simple_hp, posture_pair)
report_check(chk_hp, "int_hp / simple_hp")

tab_int_hp <- int_hp |>
  transmute(
    Muscle               = muscle,
    `Posture comparison` = PAIR_LABS[as.character(posture_pair)],
    RR                   = round(ratio, 2),
    `95% CI`             = fmt_ci(ratio_lo, ratio_hi),
    p                    = fmt_p(p.value),
    `Holm p`             = fmt_p(p_holm)
  ) |>
  arrange(Muscle, `Posture comparison`)

save_table(tab_int_hp, "table12_hemisphere_by_posture_within_muscle.md",
           caption = paste("Hemisphere x posture interaction within each muscle: ratio",
                           "of ratios (right/left ratio compared between postures);",
                           "Holm-adjusted across the 3 posture contrasts within muscle"))

# -----------------------------------------------------------------------------
# C.4 FIGURE — panel A (EMMs per muscle) + panel B (interaction forest)
# Panel A: per-subject geometric means underneath, EMMs with 95% CI on top, log
# y axis shared across facets. The right/left ratio is annotated per cell
# because the muscle main effect compresses the hemispheric separation.
# Panel B: the inferential counterpart — within each muscle, the ratio of ratios
# of right/left between postures. A within-subject difference of differences, so
# CIs are much narrower than the per-cell ratios in panel A. Contrast labels
# reuse POSTURE_LABS so both panels read identically.
# -----------------------------------------------------------------------------

ann_hp <- annot_ratio(simple_hp, emm_hp, c("muscle", "posture"))

p_hp <- ggplot(emm_hp, aes(x = posture, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_hp, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35, position = DODGE) +
  geom_point(data = d_subj_hp, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 2.8, position = DODGE) +
  geom_text(data = ann_hp, aes(x = posture, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.8, size = ANNOT_SIZE,
            fontface = "bold") +
  facet_wrap(~ muscle) +
  scale_x_discrete(labels = POSTURE_LABS) +
  scale_y_mep() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Posture", y = AXIS_MEP,
       title    = "Hemispheric asymmetry by posture, per muscle",
       subtitle = SUB_EMM)

p_int_hp <- ggplot(int_hp, aes(x = ratio, y = posture_pair, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.2) +
  geom_text(aes(label = lab_rr(ratio, p_holm)),
            vjust = -1.2, size = ANNOT_SIZE) +
  facet_wrap(~ muscle) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(PAIR_LEVELS), labels = PAIR_LABS) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) between postures, log scale",
       y = "Posture comparison",
       title    = "Posture-dependent shift in lateralisation, per muscle",
       subtitle = paste("RR > 1 = more rightward lateralisation in the first posture;",
                        "unadjusted 95% CI, Holm p"))

fig_hp <- (p_hp / p_int_hp) +
  plot_layout(heights = c(2, 1.2)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hp, "fig8_hemisphere_posture_muscle.png", width = 9, height = 8.5)

# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS D — CONDITION x POSTURE, per muscle                          ##
# ##                                                                         ##
# #############################################################################

# Shared reference grid: averaged over hemisphere with equal weights, matching
# the construction used in Analyses B and C.
emm_cpm <- emmeans(mod, ~ condition * posture * muscle, weights = "equal")

# -----------------------------------------------------------------------------
# D.1 ESTIMATED MARGINAL MEANS
# Condition x posture, per muscle (back-transformed to uV). Descriptive anchor.
# -----------------------------------------------------------------------------

emm_cp <- emm_cpm |>
  tidy_emm() |>
  add_mep() |>
  set_posture()

tab_emm_cp <- emm_cp |>
  transmute(
    Muscle     = muscle,
    Condition  = condition,
    Posture    = POSTURE_LABS[as.character(posture)],
    `MEP (uV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Muscle, Condition, Posture)

save_table(tab_emm_cp, "table13_emm_condition_posture_muscle.md",
           caption = "Estimated marginal means: condition x posture, per muscle")

# -----------------------------------------------------------------------------
# D.1b AUXILIARY DATA FOR PLOTS
# Per-subject geometric means, computed within hemisphere then averaged
# unweighted across hemispheres to match the equal-weighting of emm_cpm.
# -----------------------------------------------------------------------------

d_subj_cp <- dat |>
  group_by(subject, muscle, posture, condition, hemisphere) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

# -----------------------------------------------------------------------------
# D.2 POSTURAL EFFECT PER CELL
# Posture pairwise contrasts within each condition x muscle. "revpairwise"
# yields the later posture minus the earlier one, so a ratio > 1 means larger
# MEPs in the more extended posture. Between-subject variance does NOT cancel
# here, so CIs are wide by construction: reported for the DIRECTION of postural
# modulation. Holm across the 6 contrasts within each muscle (3 posture pairs x
# 2 conditions), matching the per-muscle correction used in Analysis C.
# -----------------------------------------------------------------------------

simple_cp <- contrast(emm_cpm,
                      method = "revpairwise",
                      by     = c("condition", "muscle"),
                      adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  add_direction(hi_lab = "later > earlier", lo_lab = "earlier > later") |>
  mutate(posture_pair = factor(contrast, levels = PAIR_LEVELS_REV))

tab_simple_cp <- simple_cp |>
  transmute(
    Muscle               = muscle,
    Condition            = condition,
    `Posture comparison` = PAIR_LABS_REV[as.character(posture_pair)],
    Ratio                = round(ratio, 2),
    `95% CI`             = fmt_ci(ratio_lo, ratio_hi),
    Direction            = direction,
    `% larger`           = sprintf("%.1f%%", pct_larger),
    p                    = fmt_p(p.value),
    `Holm p`             = fmt_p(p_holm)
  ) |>
  arrange(Muscle, Condition, `Posture comparison`)

save_table(tab_simple_cp, "table14_posture_effect_per_condition_muscle.md",
           caption = paste("Postural effect (ratio between postures) within each",
                           "condition and muscle; Holm-adjusted across the 6 contrasts",
                           "within each muscle. Descriptive: wide CIs reflect",
                           "between-subject variance that cancels in Table 15"))

# -----------------------------------------------------------------------------
# D.3 DOES THE POSTURAL EFFECT CHANGE WITH CONDITION?
# Ratio of ratios within each muscle:
#     RR = (posture_j/posture_i)_contraction / (posture_j/posture_i)_rest
# A within-subject difference of differences, so between-subject variance
# cancels and CIs are narrow. RR < 1 = contraction attenuates the postural
# effect. Holm across the 3 posture contrasts within each muscle.
# -----------------------------------------------------------------------------

int_cp <- contrast(emm_cpm,
                   interaction = c("revpairwise", "revpairwise"),
                   by          = "muscle",
                   adjust      = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |>
  ungroup() |>
  mutate(posture_pair = factor(posture_revpairwise, levels = PAIR_LEVELS_REV))

# Sanity check: each RR must equal the ratio of the two corresponding per-cell
# posture ratios (contraction / rest) in simple_cp.
chk_cp <- int_cp |>
  transmute(muscle, pair = as.character(posture_pair), rr = ratio) |>
  left_join(
    simple_cp |>
      transmute(muscle, pair = as.character(posture_pair), condition, ratio) |>
      pivot_wider(names_from = condition, values_from = ratio),
    by = c("muscle", "pair")
  ) |>
  mutate(rr_expected = contraction / rest,
         ok = abs(log(rr) - log(rr_expected)) < 1e-6)

report_check(chk_cp, "int_cp / simple_cp")

tab_int_cp <- int_cp |>
  transmute(
    Muscle               = muscle,
    `Posture comparison` = PAIR_LABS_REV[as.character(posture_pair)],
    RR                   = round(ratio, 2),
    `95% CI`             = fmt_ci(ratio_lo, ratio_hi),
    p                    = fmt_p(p.value),
    `Holm p`             = fmt_p(p_holm)
  ) |>
  arrange(Muscle, `Posture comparison`)

save_table(tab_int_cp, "table15_condition_by_posture_within_muscle.md",
           caption = paste("Condition x posture interaction within each muscle: ratio of",
                           "ratios (postural effect in contraction vs. rest);",
                           "Holm-adjusted across the 3 posture contrasts within muscle"))

# -----------------------------------------------------------------------------
# D.4 FIGURE — panel A (EMMs per muscle) + panel B (interaction forest)
# Panel A: non-parallel lines = interaction. The contraction/rest ratio is
# annotated per cell (the analogue of the R/L annotation in Analyses A–C), since
# here the colour aesthetic maps condition rather than hemisphere.
# Panel B is its inferential counterpart; RR < 1 means contraction attenuates
# the postural effect.
# -----------------------------------------------------------------------------

# Contraction vs. rest within each posture x muscle. Levels are
# c("rest", "contraction"), so "revpairwise" yields contraction - rest, i.e. the
# ratio contraction/rest after back-transformation. Descriptive only (the
# inferential quantity is the RR in panel B), so no p-value adjustment here.
cond_cp <- contrast(emm_cpm,
                    method = "revpairwise",
                    by     = c("posture", "muscle"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  set_posture()

ann_cp <- annot_ratio(cond_cp, emm_cp, c("muscle", "posture"), prefix = "C/R")

p_cp <- ggplot(emm_cp, aes(x = posture, y = mep,
                           colour = condition, group = condition)) +
  geom_line(data = d_subj_cp, aes(group = interaction(subject, condition)),
            alpha = 0.15, linewidth = 0.35, position = DODGE) +
  geom_point(data = d_subj_cp, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 2.8, position = DODGE) +
  geom_text(data = ann_cp, aes(x = posture, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.8, size = ANNOT_SIZE,
            fontface = "bold") +
  facet_wrap(~ muscle) +
  scale_x_discrete(labels = POSTURE_LABS) +
  scale_y_mep() +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  labs(x = "Wrist posture", y = AXIS_MEP,
       title    = "Postural modulation is abolished by voluntary contraction in FPB",
       subtitle = paste(SUB_EMM, "; non-parallel lines = interaction"))


p_int_cp <- ggplot(int_cp, aes(x = ratio, y = posture_pair, colour = muscle)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.7) +
  geom_point(size = 3.2) +
  geom_text(aes(label = sprintf("%.2f (p %s%s)",
                              ratio,
                              ifelse(p_holm < 0.001, "", "= "),
                              fmt_p(p_holm))),
          vjust = -1.1, size = ANNOT_SIZE - 0.2) +
  facet_wrap(~ muscle) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(PAIR_LEVELS_REV), labels = PAIR_LABS_REV) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (contraction / rest) between postures, log scale",
       y = "Posture comparison",
       title    = "Condition x posture interaction, per muscle",
       subtitle = paste("RR < 1 = contraction attenuates the postural effect;",
                        "unadjusted 95% CI, Holm p"))

fig_cp <- (p_cp / p_int_cp) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_cp, "fig9_condition_posture_muscle.png", width = 9, height = 8.5)