import os
import glob
import pandas as pd
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy import signal

# === CONFIG ===
FOLDER = os.path.expanduser("~/pCloudDrive/Archive/Professional/MS EEFD-UFRJ/Experimentos/Arquivos convertidos para análise/01")
PLOT = True  # set True to display the plots for each file

# Muscle labels for signal columns 2, 3 and 4
MUSCLE_NAMES = ["FRC", "ECR", "FPB"]

# Notch filter settings (line noise and harmonics)
NOTCH_FREQS = [60, 120, 180, 240]
NOTCH_Q = 30.0

# Band-pass filter settings
LOWCUT = 20.0
HIGHCUT = 500.0
ORDER = 4

# MEP analysis window after each stimulus
WINDOW_START = 10e-3  # 10 ms
WINDOW_END = 50e-3    # 50 ms

# Select the matplotlib backend depending on whether plots are requested
if PLOT:
    plt.switch_backend('Qt5Agg')
else:
    matplotlib.use('Agg')

folder_id = os.path.basename(os.path.normpath(FOLDER))
results = []

# --- Iterate over every CSV file inside the folder ---
for file_path in sorted(glob.glob(os.path.join(FOLDER, "*.csv"))):
    file_name = os.path.splitext(os.path.basename(file_path))[0]

    # Skip previously generated output files
    if file_name.startswith("results_MEP"):
        continue

    # Parse metadata from the file name: subject_hemisphere_type_condition
    parts = file_name.split("_")
    if len(parts) < 4:
        print(f"[{file_name}] file name does not match the expected pattern, skipped.")
        continue
    subject, hemisphere, stim_type, condition = parts[0], parts[1], parts[2], parts[3]

    # --- Load data ---
    df = pd.read_csv(file_path, header=None)

    time = df.iloc[:, 0].values
    signals_raw = [
        df.iloc[:, 1].values.astype(float),  # FRC
        df.iloc[:, 2].values.astype(float),  # ECR
        df.iloc[:, 3].values.astype(float),  # FPB
    ]
    square_wave = df.iloc[:, 4].values  # trigger channel

    # --- Sampling frequency (robust estimate) ---
    fs = 1.0 / np.median(np.diff(time))
    nyq = fs / 2

    # --- Notch filtering ---
    signals_notch = [s.copy() for s in signals_raw]
    for f0 in NOTCH_FREQS:
        if f0 >= nyq * 0.95:  # skip harmonics above Nyquist
            continue
        b, a = signal.iirnotch(f0, NOTCH_Q, fs=fs)
        signals_notch = [signal.filtfilt(b, a, s) for s in signals_notch]

    # --- Band-pass filtering ---
    b_band, a_band = signal.butter(ORDER, [LOWCUT, HIGHCUT], btype='band', fs=fs)
    signals_filt = [signal.filtfilt(b_band, a_band, s) for s in signals_notch]

    # --- Detect stimulus onsets (rising edges of the square wave) ---
    rising_edges = np.where(np.diff(square_wave) > 0.5 * np.max(square_wave))[0]

    # Convert the analysis window from seconds to samples
    start_samples = int(WINDOW_START * fs)
    end_samples = int(WINDOW_END * fs)

    # --- Compute peak-to-peak amplitude trial by trial ---
    trial = 0
    for i in range(len(rising_edges) - 1):
        stim_onset = rising_edges[i]
        win_start = stim_onset + start_samples
        win_end = stim_onset + end_samples

        # Skip trials whose window falls outside the recording
        if win_end >= len(signals_filt[0]):
            continue

        trial += 1
        for idx, sig in enumerate(signals_filt):
            window = sig[win_start:win_end]
            results.append({
                "subject": subject,
                "hemisphere": hemisphere,
                "type": stim_type,
                "condition": condition,
                "muscle": MUSCLE_NAMES[idx],
                "trial": trial,
                "MEP_amplitude": np.max(window) - np.min(window),
            })

    # --- Optional visual inspection ---
    if PLOT:
        fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)
        colors = [('blue', 'red'), ('green', 'orange'), ('purple', 'brown')]
        for ax, raw, filt, (c_raw, c_filt), name in zip(
            axes, signals_raw, signals_filt, colors, MUSCLE_NAMES
        ):
            ax.plot(time, raw, label='Raw', color=c_raw, alpha=0.3)
            ax.plot(time, filt, label='Filtered', color=c_filt)
            # Highlight each analysis window
            for i in range(len(rising_edges) - 1):
                w_start = rising_edges[i] + start_samples
                w_end = rising_edges[i] + end_samples
                if w_end >= len(filt):
                    continue
                ax.axvspan(time[w_start], time[w_end], color='green', alpha=0.3)
            ax.set_ylabel('Amplitude')
            ax.grid(True)
            ax.legend()
            ax.set_title(f'{file_name} - {name} - Analysis windows (10-50 ms)')
        axes[-1].set_xlabel('Time')
        plt.tight_layout()
        plt.show(block=True)

# --- Save all trial-by-trial results into a single CSV ---
output_path = os.path.join(FOLDER, f"results_MEP_{folder_id}.csv")
pd.DataFrame(results).to_csv(output_path, index=False)
print(f"Saved to: {output_path}")