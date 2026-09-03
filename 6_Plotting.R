# =============================================================================
# FIGURES — MEP amplitude ~ hemisphere x condition x posture x muscle
# Standalone: fits the model and plots figures tied to reported findings.
# =============================================================================

library(readr)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(patchwork)

SAVE_FIGS <- FALSE
FIG_DIR   <- "figs"
if (SAVE_FIGS) dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

options(contrasts = c("contr.sum", "contr.poly"))
options(scipen = 999)

# Asymptotic z tests, matching the inference script (n = 9780 > default limit)
emm_options(lmerTest.limit = 0, pbkrtest.limit = 0)

theme_set(theme_classic(base_size = 9))

HEMI_COLS   <- c(right = "#2b6cb0", left        = "#c53030")
COND_COLS   <- c(rest  = "#4c6ef5", contraction = "#e8590c")
MUSCLE_COLS <- c(FCR   = "#2b6cb0", ECR         = "#2f855a", FPB = "#c53030")

DODGE      <- position_dodge(width = 0.14)
DODGE_WIDE <- position_dodge(width = 0.50)
ANNOT_SIZE <- 2.6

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
  x |> mutate(ratio    = exp(estimate),
              ratio_lo = exp(lower),
              ratio_hi = exp(upper))
}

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

# =============================================================================
# 2. ESTIMATES TO PLOT
# =============================================================================

# Marginal means, back-transformed to μV (geometric means)
emm_sp <- emmeans(mod, ~ condition * posture | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

emm_hs <- emmeans(mod, ~ hemisphere * condition | muscle) |>
  tidy_emm() |>
  mutate(mep = exp(emmean), lo = exp(lower), hi = exp(upper))

# Contrasts (Holm families reproduced exactly as in the inference script)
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

int_hsm <- contrast(emmeans(mod, ~ hemisphere * condition | muscle),
                    interaction = c("pairwise", "revpairwise"),
                    adjust = "none") |>
  tidy_emm() |>
  add_ratio() |>
  mutate(p_holm = p.adjust(p.value, method = "holm"))

# Per-subject geometric means (the observed data behind the estimates)
d_subj_sp <- dat |>
  group_by(subject, muscle, posture, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

d_subj_hs <- dat |>
  group_by(subject, muscle, hemisphere, condition) |>
  summarise(mep = exp(mean(log_mep)), .groups = "drop")

# =============================================================================
# 3. FIGURE 1 — POSTURE x CONDITION x MUSCLE (primary finding)
# =============================================================================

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

# =============================================================================
# 4. FIGURE 2 — FPB HEMISPHERE x CONDITION (secondary finding)
# =============================================================================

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

# =============================================================================
# 5. SUPPLEMENTARY — all posture contrasts
# =============================================================================

p_con_spm <- ggplot(con_spm, aes(x = ratio, y = contrast, colour = condition)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ratio_lo, xmax = ratio_hi),
                orientation = "y", width = 0.12, linewidth = 0.6,
                position = DODGE_WIDE) +
  geom_point(size = 2.8, position = DODGE_WIDE) +
  facet_wrap(~ muscle) +
  scale_x_log10() +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  labs(x = "MEP ratio between postures (log scale)", y = "Posture contrast",
       title    = "Posture contrasts within each condition and muscle",
       subtitle = "Unadjusted 95% CI; p-values Holm-corrected across all 18 contrasts")

save_fig(p_con_spm, "figS1_posture_contrasts.png", width = 9, height = 3.8)

# =============================================================================
# 6. FIGURE 3 — HEMISPHERE x CONDITION, all muscles
#    (Figure 2's means panel without the FPB filter)
# =============================================================================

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
