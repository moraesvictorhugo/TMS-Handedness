# =============================================================================
# FIGURES ONLY — MEP amplitude ~ hemisphere x condition x posture x muscle
# Fits the model and builds the figures. No tables, no sanity checks.
# =============================================================================

library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(scales)
library(patchwork)

# ---- Output switch -----------------------------------------------------------
SAVE_FIGS <- FALSE
FIG_DIR   <- "figs"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Global options ----------------------------------------------------------
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)
emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000,
            lmer.df = "satterthwaite")

# ---- Plot defaults, palettes, shared settings -------------------------------
theme_set(theme_classic(base_size = 11))

HEMI_COLS    <- c(right = "#2b6cb0", left        = "#c53030")
COND_COLS    <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS  <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")
POSTURE_COLS <- c(N45   = "#5f3dc4", `0`         = "#1098ad", P45 = "#e8590c")

MUSCLE_LEVELS <- names(MUSCLE_COLS)

DODGE      <- position_dodge(width = 0.14)
ANNOT_SIZE <- 2.5

scale_y_mep <- function() {
  scale_y_log10(labels = scales::comma,
                expand = expansion(mult = c(0.05, 0.12)))
}

scale_x_ratio <- function(mult = 0.12) {
  scale_x_log10(labels = scales::comma,
                expand = expansion(mult = c(mult, mult)))
}

AXIS_MEP <- "MEP amplitude (μV, back-transformed)"
SUB_EMM  <- "Estimated marginal means (95% CI) over per-subject geometric means"

POSTURE_LEVELS <- c("N45", "0", "P45")
POSTURE_LABS   <- c(N45 = "\u221245\u00b0", `0` = "0\u00b0", P45 = "+45\u00b0")

make_pair_labs <- function(levels) {
  setNames(
    vapply(strsplit(levels, " - ", fixed = TRUE),
           function(p) paste(POSTURE_LABS[p], collapse = " vs "),
           character(1)),
    levels
  )
}

PAIR_LEVELS     <- c("N45 - 0", "N45 - P45", "0 - P45")
PAIR_LEVELS_REV <- c("0 - N45", "P45 - 0", "P45 - N45")
PAIR_LABS       <- make_pair_labs(PAIR_LEVELS)
PAIR_LABS_REV   <- make_pair_labs(PAIR_LEVELS_REV)

# ---- Helpers ----------------------------------------------------------------
save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot, width = width, height = height, dpi = dpi)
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
  x |> mutate(ratio = exp(estimate), ratio_lo = exp(lower), ratio_hi = exp(upper))
}

add_mep <- function(x) {
  x |> mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))
}

set_posture <- function(x) {
  x |> mutate(posture = factor(posture, levels = POSTURE_LEVELS))
}

fmt_p  <- function(p) format.pval(p, digits = 2, eps = 0.001)
lab_rr <- function(ratio, p) sprintf("RR = %.2f, p = %s", ratio, fmt_p(p))

# Places the per-cell ratio label above the tallest CI of each cell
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

# =============================================================================
# A — HEMISPHERE x CONDITION, per muscle
# =============================================================================

emm_hs <- emmeans(mod, ~ hemisphere * condition | muscle) |>
  tidy_emm() |>
  add_mep()

d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

simple_hs <- contrast(emmeans(mod, ~ hemisphere | condition * muscle),
                      method = "pairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio()

int_hsm <- contrast(emmeans(mod, ~ hemisphere * condition | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_BH = p.adjust(p.value, method = "BH"))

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
  geom_text(aes(label = lab_rr(ratio, p_BH)), vjust = -1.2, size = ANNOT_SIZE) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(MUSCLE_LEVELS)) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) contraction vs rest, log scale",
       y = "Muscle",
       title    = "The condition-dependent reversal is specific to FPB",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, BH p")

fig_hs_all <- (p_hs / p_int_hsm) +
  plot_layout(heights = c(2, 1.2)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hs_all, "fig4_hemisphere_condition_muscles.png", width = 9, height = 8)

# --- FPB focus ---------------------------------------------------------------
d_fpb      <- filter(emm_hs,    muscle == "FPB")
d_subj_fpb <- filter(d_subj_hs, muscle == "FPB")
ann_fpb    <- filter(ann_hs,    muscle == "FPB")

rr_fpb   <- filter(int_hsm, muscle == "FPB")
rr_label <- sprintf("hemisphere x condition: RR = %.2f [%.2f, %.2f], BH p = %s",
                    rr_fpb$ratio, rr_fpb$ratio_lo, rr_fpb$ratio_hi,
                    fmt_p(rr_fpb$p_BH))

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

# =============================================================================
# B — HEMISPHERE x CONDITION x POSTURE
# =============================================================================

emm_hcp <- emmeans(mod, ~ hemisphere * condition * posture, weights = "equal")

emm_hc <- emm_hcp |> tidy_emm() |> add_mep() |> set_posture()

d_subj_hc <- dat |>
  group_by(subject, posture, hemisphere, condition, muscle) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, posture, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

simple_hc <- contrast(emm_hcp, method = "pairwise",
                      by = c("condition", "posture"), adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  set_posture()

int_hc <- contrast(emm_hcp, interaction = c("pairwise", "revpairwise"),
                   by = "posture", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_BH = p.adjust(p.value, method = "BH")) |>
  set_posture()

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
  geom_text(aes(label = lab_rr(ratio, p_BH)), vjust = -1.2, size = ANNOT_SIZE) +
  scale_x_ratio(0.08) +
  scale_y_discrete(limits = rev(POSTURE_LEVELS), labels = POSTURE_LABS) +
  scale_colour_manual(values = POSTURE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) contraction vs rest, log scale",
       y = "Posture",
       title    = "Condition-dependent shift in lateralisation, per posture",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, BH p")

fig_hc <- (p_hc / p_int_hc) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hc, "fig6_hemisphere_condition_posture.png", width = 7.5, height = 8)

# =============================================================================
# C — HEMISPHERE x POSTURE x MUSCLE
# =============================================================================

emm_hpm <- emmeans(mod, ~ hemisphere * posture * muscle, weights = "equal")

emm_hp <- emm_hpm |> tidy_emm() |> add_mep() |> set_posture()

d_subj_hp <- dat |>
  group_by(subject, muscle, posture, hemisphere, condition) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, hemisphere) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

simple_hp <- contrast(emm_hpm, method = "pairwise",
                      by = c("posture", "muscle"), adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  set_posture()

int_hp <- contrast(emm_hpm, interaction = c("pairwise", "pairwise"),
                   by = "muscle", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_BH = p.adjust(p.value, method = "BH")) |>
  ungroup() |>
  mutate(posture_pair = factor(posture_pairwise, levels = PAIR_LEVELS))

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
  geom_text(aes(label = lab_rr(ratio, p_BH)), vjust = -1.2, size = ANNOT_SIZE) +
  facet_wrap(~ muscle) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(PAIR_LEVELS), labels = PAIR_LABS) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (right / left) between postures, log scale",
       y = "Posture comparison",
       title    = "Posture-dependent shift in lateralisation, per muscle",
       subtitle = paste("RR > 1 = more rightward lateralisation in the first posture;",
                        "unadjusted 95% CI, BH p"))

fig_hp <- (p_hp / p_int_hp) +
  plot_layout(heights = c(2, 1.2)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_hp, "fig8_hemisphere_posture_muscle.png", width = 9, height = 8.5)

# =============================================================================
# D — CONDITION x POSTURE, per muscle
# =============================================================================

emm_cpm <- emmeans(mod, ~ condition * posture * muscle, weights = "equal")

emm_cp <- emm_cpm |> tidy_emm() |> add_mep() |> set_posture()

d_subj_cp <- dat |>
  group_by(subject, muscle, posture, condition, hemisphere) |>
  summarise(log_mep = mean(log_mep), .groups = "drop") |>
  group_by(subject, muscle, posture, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop") |>
  set_posture()

# Contraction / rest per posture x muscle (annotation in panel A)
cond_cp <- contrast(emm_cpm, method = "revpairwise",
                    by = c("posture", "muscle"), adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  set_posture()

int_cp <- contrast(emm_cpm, interaction = c("revpairwise", "revpairwise"),
                   by = "muscle", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  group_by(muscle) |>
  mutate(p_BH = p.adjust(p.value, method = "BH")) |>
  ungroup() |>
  mutate(posture_pair = factor(posture_revpairwise, levels = PAIR_LEVELS_REV))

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
  geom_text(aes(label = sprintf("%.2f (p %s%s)", ratio,
                                ifelse(p_BH < 0.001, "", "= "), fmt_p(p_BH))),
            vjust = -1.1, size = ANNOT_SIZE - 0.2) +
  facet_wrap(~ muscle) +
  scale_x_ratio() +
  scale_y_discrete(limits = rev(PAIR_LEVELS_REV), labels = PAIR_LABS_REV) +
  scale_colour_manual(values = MUSCLE_COLS, guide = "none") +
  labs(x = "Ratio of ratios: (contraction / rest) between postures, log scale",
       y = "Posture comparison",
       title    = "Condition x posture interaction, per muscle",
       subtitle = paste("RR < 1 = contraction attenuates the postural effect;",
                        "unadjusted 95% CI, BH p"))

fig_cp <- (p_cp / p_int_cp) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig_cp, "fig9_condition_posture_muscle.png", width = 9, height = 8.5)