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

# =============================================================================
# 2. Exploring interactions
# =============================================================================



# emmip(mod, eixo_x ~ linhas | painel)


# condition × posture, dentro de cada hemisphere
emmip(mod, condition ~ posture | hemisphere)

# posture × condition, dentro de cada hemisphere
emmip(mod, posture ~ condition | hemisphere)

# hemisphere × posture, dentro de cada condition
emmip(mod, hemisphere ~ posture | condition)

# hemisphere × condition, dentro de cada posture
emmip(mod, hemisphere ~ condition | posture)

# condition x posture, dentro de cada músculo
emmip(mod, condition ~ posture | muscle, CIs = TRUE)


emmeans(mod, ~ hemisphere | condition * posture)
pairs(emmeans(mod, ~ hemisphere | condition * posture))





contrast(
  emmeans(mod, ~ hemisphere * condition | posture),
  interaction = "pairwise"
)


contrast(
  emmeans(mod, ~ hemisphere * posture | condition),
  interaction = "pairwise"
)































##### 1st step -> Visual exploration

# Médias estimadas
emm <- emmeans(mod, ~ hemisphere * condition * posture)

emm_df <- as.data.frame(emm)

ggplot(emm_df, aes(x = condition, y = emmean, color = hemisphere, group = hemisphere)) +
  geom_line() +
  geom_point() +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15) +
  facet_wrap(~ posture) +
  theme_minimal() +
  labs(y = "Média estimada", title = "Interação hemisphere × condition × posture")


# Isso mostra visualmente onde as linhas de hemisphere se cruzam (interação) em cada condição/postura.

##### 2nd Onde está o efeito?

# Efeitos simples: testa o efeito de cada fator dentro de cada combinação dos outros
joint_tests(mod, by = "posture")  # hemisphere e condition dentro de cada postura
joint_tests(mod, by = c("posture", "condition"))  # hemisphere dentro de cada combinação


# O joint_tests te diz qual fator tem efeito onde. Foque nos termos de interação que continuarem significativos.

##### 3rd Desdobrando: Efeitos SImples

# Efeito de hemisphere dentro de cada combinação condition × posture
simple <- emmeans(modelo, ~ hemisphere | condition * posture)
simple

##### 4th Contrastes pairwise (quais médias diferem?)

# Comparar todas as combinações, agrupadas por hemisphere
contrastes <- emmeans(modelo, ~ condition * posture | hemisphere)
pairs(contrastes, adjust = "bonferroni")  # ou "tukey"

# Ou direto: comparar condições dentro de cada hemisphere × posture
contrastes2 <- emmeans(modelo, ~ condition | hemisphere * posture)
pairs(contrastes2)

##### 5th Multiples comparisons with adjust

pairs(simple, adjust = "bonferroni")  # ajuste para muitas comparações



