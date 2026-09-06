# =============================================================================
# FIGURES — MEP amplitude ~ hemisphere x condition x posture x muscle
# Standalone: fits the model and plots figures tied to reported findings.
# =============================================================================

# --- Packages
library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(patchwork)
library(knitr)

# --- Output switches: when TRUE, figures/tables are written to disk (dirs created on demand)
SAVE_FIGS <- FALSE
FIG_DIR   <- "figs"
SAVE_TABLES <- FALSE
TABLE_DIR   <- "tables"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
if (SAVE_TABLES) dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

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

# Formats a [lower, upper] pair as a single "lo – hi" string for compact tables
fmt_ci <- function(lo, hi, digits = 2) {
  sprintf("%.*f – %.*f", digits, lo, digits, hi)
}

# --- Global options: sum-to-zero contrasts (Type III style effects) and no
#     scientific notation in printed output
options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# Satterthwaite df (finite), matching the inference script:
# n = 9780 exceeds the emmeans default limit (3000), so the limits are raised
# to keep t/F tests with finite df (required for eta squared) instead of
# falling back to asymptotic z / chi-square tests.
emm_options(lmerTest.limit = 12000, pbkrtest.limit = 12000, lmer.df = "satterthwaite")

# --- Plot defaults: minimal theme sized for publication figures
theme_set(theme_classic(base_size = 9))

# --- Fixed palettes so each factor level keeps the same color across all figures
HEMI_COLS   <- c(right = "#2b6cb0", left        = "#c53030")
COND_COLS   <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")

# --- Shared dodging/annotation settings to keep panels visually consistent
DODGE      <- position_dodge(width = 0.14)
DODGE_WIDE <- position_dodge(width = 0.50)
ANNOT_SIZE <- 2.6

# --- Prints a ggplot object and optionally exports it at print resolution
save_fig <- function(plot, name, width = 7.2, height = 5, dpi = 600) {
  print(plot)
  if (SAVE_FIGS) {
    ggsave(file.path(FIG_DIR, name), plot, width = width, height = height, dpi = dpi)
    message("saved: ", file.path(FIG_DIR, name))
  }
  invisible(plot)
}

# --- Converts an emmeans object to a tidy tibble with CIs/p-values,
#     standardizing CI column names (t-based or asymptotic) to lower/upper
tidy_emm <- function(x) {
  x |>
    summary(infer = TRUE) |>
    as_tibble() |>
    rename_with(~ "lower", matches("^(lower\\.CL|asymp\\.LCL)$")) |>
    rename_with(~ "upper", matches("^(upper\\.CL|asymp\\.UCL)$"))
}

# --- Back-transforms log-scale estimates/CIs into multiplicative ratios (fold-changes)
add_ratio <- function(x) {
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

# --- Formats p-values, collapsing anything below 0.001 to "<0.001"
fmt_p <- function(p) format.pval(p, digits = 2, eps = 0.001)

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
    posture    = factor(posture, levels = c("N45", "0", "P45")),
    muscle     = factor(muscle, levels = c("FCR", "ECR", "FPB"))
  )

mod <- lmer(log_mep ~ hemisphere * condition * posture * muscle +
              (1 + hemisphere + condition + posture + muscle | subject),
            data = dat, REML = TRUE,
            control = lmerControl(optimizer = "bobyqa",
                                  optCtrl = list(maxfun = 2e5)))


# #############################################################################
# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS A — HEMISPHERE x CONDITION, per muscle                        ##
# ##                                                                         ##
# #############################################################################
# #############################################################################

# -----------------------------------------------------------------------------
# A.1 ESTIMATED MARGINAL MEANS
# Hemisphere x condition, per muscle (back-transformed to μV)
# -----------------------------------------------------------------------------

emm_hs <- emmeans(mod, ~ hemisphere * condition | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

# -----------------------------------------------------------------------------
# A.2 CONTRASTS
# Hemisphere x condition interaction, per muscle; Holm across 3
# -----------------------------------------------------------------------------

int_hsm <- contrast(emmeans(mod, ~ hemisphere * condition | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

# -----------------------------------------------------------------------------
# A.3 AUXILIARY DATA FOR PLOTS
# Per-subject geometric means (observed data behind the estimates)
# -----------------------------------------------------------------------------

d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

# -----------------------------------------------------------------------------
# A.4 REPORT TABLE — EMMs
# Hemisphere x condition, per muscle (MEP amplitude, μV, with 95% CI)
# -----------------------------------------------------------------------------

tab_emm_hs <- emm_hs |>
  transmute(
    Muscle     = muscle,
    Hemisphere = hemisphere,
    Condition  = condition,
    `MEP (µV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Muscle, Hemisphere, Condition)

save_table(tab_emm_hs, "table1_emm_hemisphere_condition.md",
          caption = "Estimated marginal means: hemisphere x condition, per muscle")

# -----------------------------------------------------------------------------
# A.5 REPORT TABLE — CONTRASTS
# Hemisphere x condition interaction, per muscle
# (ratio of ratios, 95% CI, unadjusted p, Holm-adjusted p across 3 contrasts)
# -----------------------------------------------------------------------------

tab_int_hsm <- int_hsm |>
  transmute(
    Muscle    = muscle,
    `RR`      = round(ratio, 2),
    `95% CI`  = fmt_ci(ratio_lo, ratio_hi),
    `p`       = fmt_p(p.value),
    `Holm p`  = fmt_p(p_holm)
  ) |>
  arrange(Muscle)

save_table(tab_int_hsm, "table5_interaction_hemisphere_condition.md",
          caption = "Hemisphere x condition interaction (ratio of ratios), per muscle; Holm-adjusted across 3 contrasts")

# -----------------------------------------------------------------------------
# A.6 FIGURE — overview across all muscles
# -----------------------------------------------------------------------------

p_hs <- ggplot(emm_hs, aes(x = condition, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_hs, aes(group = interaction(subject, hemisphere)),
            alpha = 0.15, linewidth = 0.35) +
  geom_point(data = d_subj_hs, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere") +
  labs(x = "Condition", y = "MEP amplitude (μV, back-transformed)",
       title    = "Hemispheric asymmetry by condition, per muscle",
       subtitle = "Estimated marginal means (95% CI) over per-subject geometric means")

save_fig(p_hs, "fig3_hemisphere_all_muscles.png", width = 9, height = 4)

# -----------------------------------------------------------------------------
# A.7 FIGURE — FPB focus (panel A) + interaction forest (panel B)
# -----------------------------------------------------------------------------

d_fpb      <- filter(emm_hs,    muscle == "FPB")
d_subj_fpb <- filter(d_subj_hs, muscle == "FPB")

rr_fpb   <- filter(int_hsm, muscle == "FPB")
rr_label <- sprintf("hemisphere x condition: RR = %.2f [%.2f, %.2f], Holm p = %s",
                    rr_fpb$ratio, rr_fpb$ratio_lo, rr_fpb$ratio_hi,
                    fmt_p(rr_fpb$p_holm))

p_fpb <- ggplot(d_fpb, aes(x = condition, y = mep,
                           colour = hemisphere, group = hemisphere)) +
  geom_line(data = d_subj_fpb, aes(group = interaction(subject, hemisphere)),
            alpha = 0.18, linewidth = 0.4) +
  geom_point(data = d_subj_fpb, alpha = 0.25, size = 1.2, position = DODGE) +
  geom_line(linewidth = 1.1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.7, position = DODGE) +
  geom_point(size = 3, position = DODGE) +
  labs(x = "Condition", y = "MEP amplitude (μV, back-transformed)",
       title    = "FPB: hemispheric asymmetry reverses with muscle condition",
       subtitle = rr_label) +
  scale_y_log10() +
  scale_colour_manual(values = HEMI_COLS, name = "Hemisphere")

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
       title    = "The condition-dependent reversal is specific to FPB",
       subtitle = "RR > 1 = rightward shift with contraction; unadjusted 95% CI, Holm p")

fig2 <- (p_fpb / p_int_hsm) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig2, "fig2_hemisphere.png", width = 6, height = 7.5)


# #############################################################################
# #############################################################################
# ##                                                                         ##
# ##   ANALYSIS B — CONDITION x POSTURE, per muscle                          ##
# ##                                                                         ##
# #############################################################################
# #############################################################################

# -----------------------------------------------------------------------------
# B.1 ESTIMATED MARGINAL MEANS
# Condition x posture, per muscle (back-transformed to μV)
# -----------------------------------------------------------------------------

emm_sp <- emmeans(mod, ~ condition * posture | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

# -----------------------------------------------------------------------------
# B.2 CONTRASTS
# (a) Posture pairwise contrasts within each condition x muscle cell
#     (P45-0, 0-N45, P45-N45); Holm-corrected across all 18 contrasts
# (b) Condition x posture interaction (difference of posture effects between
#     contraction and rest), per muscle; RR = ratio of ratios; Holm across 9
# -----------------------------------------------------------------------------

con_spm <- contrast(emmeans(mod, ~ posture | condition * muscle),
                    method = "revpairwise", adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

int_spm <- contrast(emmeans(mod, ~ condition * posture | muscle),
                    interaction = c("revpairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

# -----------------------------------------------------------------------------
# B.3 AUXILIARY DATA FOR PLOTS
# Per-subject geometric means (observed data behind the estimates)
# -----------------------------------------------------------------------------

d_subj_sp <- dat |>
  group_by(subject, muscle, posture, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

# -----------------------------------------------------------------------------
# B.4 REPORT TABLE — EMMs
# Condition x posture, per muscle (MEP amplitude, μV, with 95% CI)
# -----------------------------------------------------------------------------

tab_emm_sp <- emm_sp |>
  transmute(
    Muscle     = muscle,
    Condition  = condition,
    Posture    = posture,
    `MEP (µV)` = round(mep, 2),
    `95% CI`   = fmt_ci(lo, hi)
  ) |>
  arrange(Muscle, Condition, Posture)

save_table(tab_emm_sp, "table2_emm_condition_posture.md",
          caption = "Estimated marginal means: condition x posture, per muscle")

# -----------------------------------------------------------------------------
# B.5 REPORT TABLE — CONTRASTS (simple effects)
# Posture pairwise contrasts, per condition x muscle
# (ratio, 95% CI, unadjusted p, Holm-adjusted p across 18 contrasts)
# -----------------------------------------------------------------------------

tab_con_spm <- con_spm |>
  transmute(
    Muscle      = muscle,
    Condition   = condition,
    Contrast    = contrast,
    `Ratio`     = round(ratio, 2),
    `95% CI`    = fmt_ci(ratio_lo, ratio_hi),
    `p`         = fmt_p(p.value),
    `Holm p`    = fmt_p(p_holm)
  ) |>
  arrange(Muscle, Condition, Contrast)

save_table(tab_con_spm, "table3_posture_contrasts.md",
          caption = "Posture pairwise contrasts (revpairwise) within condition x muscle; Holm-adjusted across 18 contrasts")

# -----------------------------------------------------------------------------
# B.6 REPORT TABLE — CONTRASTS (interaction)
# Condition x posture interaction, per muscle
# (ratio of ratios, 95% CI, unadjusted p, Holm-adjusted p across 9 contrasts)
# -----------------------------------------------------------------------------

tab_int_spm <- int_spm |>
  transmute(
    Muscle       = muscle,
    `Posture pair` = posture_revpairwise,
    `RR`         = round(ratio, 2),
    `95% CI`     = fmt_ci(ratio_lo, ratio_hi),
    `p`          = fmt_p(p.value),
    `Holm p`     = fmt_p(p_holm)
  ) |>
  arrange(Muscle, `Posture pair`)

save_table(tab_int_spm, "table4_interaction_condition_posture.md",
          caption = "Condition x posture interaction (ratio of ratios), per muscle; Holm-adjusted across 9 contrasts")

# -----------------------------------------------------------------------------
# B.7 FIGURE — EMMs (panel A) + interaction forest (panel B)
# -----------------------------------------------------------------------------

p_spm <- ggplot(emm_sp, aes(x = posture, y = mep,
                            colour = condition, group = condition)) +
  geom_line(data = d_subj_sp, aes(group = interaction(subject, condition)),
            alpha = 0.15, linewidth = 0.35) +
  geom_point(data = d_subj_sp, alpha = 0.18, size = 1, position = DODGE) +
  geom_line(linewidth = 1, position = DODGE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08,
                linewidth = 0.6, position = DODGE) +
  geom_point(size = 2.5, position = DODGE) +
  facet_wrap(~ muscle) +
  scale_y_log10() +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  labs(x = "Wrist posture", y = "MEP amplitude (μV, back-transformed)",
       title    = "Postural modulation is abolished by voluntary contraction in FPB",
       subtitle = "Estimated marginal means (95% CI) over per-subject geometric means; non-parallel lines = interaction")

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
       title    = "Condition x posture interaction per muscle",
       subtitle = "RR < 1 = contraction attenuates the postural effect; unadjusted 95% CI, Holm p over 9 contrasts")

fig1 <- (p_spm / p_int_spm) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A")

save_fig(fig1, "fig1_posture.png", width = 9, height = 7.6)
