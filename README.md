# TMS-Handedness

Analysis pipeline for a single-pulse transcranial magnetic stimulation (TMS)
study on hemispheric asymmetry of corticospinal excitability in relation to
handedness, indexed by motor evoked potential (MEP) amplitude.

## Overview

Within-subject design with 14 participants and 9,761 trials. MEP amplitude was
recorded from three upper-limb muscles (FCR, ECR, FPB) of the dominant and
non-dominant sides under two conditions (rest, contraction) across three wrist
postures (−45°, 0°, +45°). In the analysis the hemispheres are coded HD/HE
(labelled right/left), the conditions R/C (rest/contraction) and the postures
N45/0/P45. Inference is run on log-transformed MEP amplitude.

## Pipeline

### 1. Signal processing (Python)

- `processing_functions.py` — shared signal-processing engine: loads the
  recordings, applies a notch filter (60 Hz and its harmonics 120/180/240 Hz)
  followed by a band-pass filter (20–500 Hz), detects stimulus onsets on the
  trigger channel, computes trial-by-trial peak-to-peak MEP amplitudes
  (10–50 ms window), and produces inspection plots.
- `1_main_processing.py` — entry point for the processing step; holds the
  configuration (raw-data folder, muscle names, filter settings, MEP window)
  and calls `processing_functions.run()`.
- `1c_remove_outliers.py` — excludes trials with MEP amplitude below 50 µV.
- `1d_normalization_and_grouping_for_ANOVA.py` — normalizes MEP amplitudes
  within subject and muscle (top-3 mean) and aggregates them for use by the
  legacy RM-ANOVA script.

### 2. Statistical analysis (R)

- `dependencies.R` — helper that loads the R packages used across the scripts
  (readr, dplyr, lme4, lmerTest, emmeans, performance, see, ggplot2, car,
  DHARMa, broom.mixed).
- `3_LMM_model_selection.R` — systematic selection of random- and fixed-effect
  structures (REML/ML, likelihood-ratio tests, information criteria, fit-health
  checks).
- `4_LMM_model_diagnostics.R` — model diagnostics: residuals, convergence,
  singularity, variance components, and outlier sensitivity.
- `5_LMM_ANOVA.R` — final linear mixed-effects model on log-transformed MEP
  amplitude; Type III ANOVA (Satterthwaite) and partial eta squared.
- `6_EMMs_Contrasts.R` — estimated marginal means, pairwise comparisons
  (BH-corrected) and interaction contrasts (ratio of ratios).
- `7_Plotting.R` — manuscript figures (fig4–fig9) written to `figs/`.
- `8_sensitivity.R` — sensitivity analysis on per-cell means of
  log-transformed MEP amplitude (one equally weighted value per subject and
  design cell, so cells with many trials do not dominate); LMM with subject as
  a random effect and Type III ANOVA (Satterthwaite).
- `2_anova_rm.R` — legacy repeated-measures ANOVA (ez) on the grouped and
  normalized data; superseded by the LMM pipeline above.

## Reproducibility

Python dependencies are managed with `uv` (`pyproject.toml`); R dependencies
with `renv` (`renv.lock`). Raw EMG recordings are stored outside the
repository; point the `FOLDER` variable in `1_main_processing.py` at a local
copy to rerun the processing step. Processed datasets live in `data/`.

## Repository layout

- `data/` — processed datasets:
  `results_reprocessed_all_trials.csv`,
  `results_reprocessed_all_trials_cleaned.csv`,
  `grouped_and_normalized_data_for_anova.csv`, `average_data.ods`
- `cache/` — cached fitted models (`mod_full.rds`)
- `figs/` — generated figures
- `figs_old/` — legacy figures (superseded)
- `processing_functions.py` — shared Python signal-processing implementation
- `dependencies.R` — R package-loading helper
