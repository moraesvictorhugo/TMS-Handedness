# TMS-Handedness

Analysis pipeline for a single-pulse transcranial magnetic stimulation (TMS)
study on hemispheric asymmetry of corticospinal excitability in relation to
handedness, indexed by motor evoked potential (MEP) amplitude.

## Overview

Within-subject design with 14 participants and 9,761 trials. MEP amplitude was
recorded from three muscles of the dominant and non-dominant upper limbs under
two conditions (rest, contraction) across three postures (−45°, 0°, +45°).

## Pipeline

### 1. Signal processing (Python)

- `1b_mep_processing.py` — filters raw EMG (notch at 60 Hz and harmonics;
  band-pass 20–500 Hz), detects stimulus onsets from the trigger channel, and
  computes trial-by-trial peak-to-peak MEP amplitudes (10–50 ms window).
- `1c_remove_outliers.py` — excludes trials with MEP amplitude below 50 µV.
- `1d_normalization_and_grouping_for_ANOVA.py` — normalizes MEP amplitudes
  within subject and muscle, then aggregates them for analysis.

### 2. Statistical analysis (R)

- `3_LMM_model_selection.R` — systematic selection of random- and fixed-effect
  structures (REML/ML, likelihood-ratio tests, information criteria).
- `5_LMM_ANOVA.R` — final linear mixed-effects model on log-transformed MEP
  amplitude; Type III ANOVA (Satterthwaite) and partial eta squared.
- `4_LMM_model_diagnostics.R` — model diagnostics: residuals, convergence,
  singularity, and outlier sensitivity.
- `6_EMMs_Contrasts_Plotting.R` — estimated marginal means, pairwise
  and interaction contrasts, and manuscript figures.
- `7_sensitivity.R` — sensitivity analysis on per-cell means of log-transformed
  MEP amplitude (one equally weighted value per subject and design cell, so
  cells with many trials do not dominate); LMM with subject as a random effect
  and Type III ANOVA (Satterthwaite).

## Reproducibility

Python dependencies are managed with `uv` (`pyproject.toml`); R dependencies
with `renv` (`renv.lock`). Raw EMG recordings are stored outside the
repository; processed datasets live in `data/`.

## Repository layout

- `data/` — processed datasets
- `cache/` — cached fitted models
- `figs/` — generated figures
