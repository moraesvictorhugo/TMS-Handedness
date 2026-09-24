import os
import glob
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from scipy import signal


def parse_file_name(file_name):
    """Extract metadata (subject, hemisphere, type, condition) from the file name.

    Returns a tuple (subject, hemisphere, stim_type, condition) or None if the
    file name does not match the expected pattern (at least 4 underscore parts).
    """
    parts = file_name.split("_")
    if len(parts) < 4:
        return None
    return parts[0], parts[1], parts[2], parts[3]


def load_signals(file_path):
    """Load time, raw signals (columns 1-3) and the trigger channel (column 4)."""
    df = pd.read_csv(file_path, header=None)

    time = df.iloc[:, 0].values
    signals_raw = [
        df.iloc[:, 1].values.astype(float),  # FRC
        df.iloc[:, 2].values.astype(float),  # ECR
        df.iloc[:, 3].values.astype(float),  # FPB
    ]
    square_wave = df.iloc[:, 4].values  # trigger channel

    return time, signals_raw, square_wave


def estimate_fs(time):
    """Robust estimate of the sampling frequency (Hz)."""
    return 1.0 / np.median(np.diff(time))


def apply_filters(signals, fs, notch_freqs, notch_q, lowcut, highcut, order):
    """Apply notch (line noise and harmonics) and band-pass filtering."""
    nyq = fs / 2

    # --- Notch filtering ---
    signals_notch = [s.copy() for s in signals]
    for f0 in notch_freqs:
        if f0 >= nyq * 0.95:  # skip harmonics above Nyquist
            continue
        b, a = signal.iirnotch(f0, notch_q, fs=fs)
        signals_notch = [signal.filtfilt(b, a, s) for s in signals_notch]

    # --- Band-pass filtering ---
    b_band, a_band = signal.butter(order, [lowcut, highcut], btype='band', fs=fs)
    signals_filt = [signal.filtfilt(b_band, a_band, s) for s in signals_notch]

    return signals_filt


def detect_stimulus(square_wave):
    """Detect stimulus onsets (rising edges of the square wave)."""
    return np.where(np.diff(square_wave) > 0.5 * np.max(square_wave))[0]


def compute_mep_amplitudes(signals_filt, rising_edges, fs, window_start, window_end, muscle_names, metadata):
    """Compute trial-by-trial peak-to-peak MEP amplitudes.

    Returns (results, start_samples, end_samples) where results is a list of
    dicts already tagged with the file metadata, and the sample offsets are
    returned for plotting purposes.
    """
    start_samples = int(window_start * fs)
    end_samples = int(window_end * fs)
    n_samples = len(signals_filt[0])

    results = []
    trial = 0
    for i in range(len(rising_edges)):
        stim_onset = rising_edges[i]
        win_start = stim_onset + start_samples
        win_end = stim_onset + end_samples

        # Skip trials whose window falls outside the recording
        if win_end >= n_samples:
            continue

        trial += 1
        for idx, sig in enumerate(signals_filt):
            window = sig[win_start:win_end]
            results.append({
                "subject": metadata["subject"],
                "hemisphere": metadata["hemisphere"],
                "type": metadata["type"],
                "condition": metadata["condition"],
                "muscle": muscle_names[idx],
                "trial": trial,
                "MEP_amplitude": np.max(window) - np.min(window),
            })

    return results, start_samples, end_samples


def plot_inspection(file_name, time, signals_raw, signals_filt, rising_edges,
                    start_samples, end_samples, muscle_names):
    """Show raw and filtered signals with the MEP analysis windows highlighted."""
    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)
    colors = [('blue', 'red'), ('green', 'orange'), ('purple', 'brown')]
    for ax, raw, filt, (c_raw, c_filt), name in zip(
        axes, signals_raw, signals_filt, colors, muscle_names
    ):
        ax.plot(time, raw, label='Raw', color=c_raw, alpha=0.3)
        ax.plot(time, filt, label='Filtered', color=c_filt)
        # Highlight each analysis window
        for i in range(len(rising_edges)):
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


def run(folder, export_data=True, plot=True, muscle_names=None, notch_freqs=None,
        notch_q=30.0, lowcut=20.0, highcut=500.0, order=4,
        window_start=10e-3, window_end=50e-3):
    """Run the MEP processing pipeline for every CSV inside `folder`.

    Returns the path of the exported CSV, or None if export_data is False.
    """
    if muscle_names is None:
        muscle_names = ["FRC", "ECR", "FPB"]
    if notch_freqs is None:
        notch_freqs = [60, 120, 180, 240]

    # Select the matplotlib backend depending on whether plots are requested
    if plot:
        plt.switch_backend('Qt5Agg')
    else:
        matplotlib.use('Agg')

    folder_id = os.path.basename(os.path.normpath(folder))
    results = []
    n_files = 0

    # --- Iterate over every CSV file inside the folder ---
    for file_path in sorted(glob.glob(os.path.join(folder, "*.csv"))):
        file_name = os.path.splitext(os.path.basename(file_path))[0]

        # Skip previously generated output files
        if file_name.startswith("results_MEP"):
            continue

        metadata = parse_file_name(file_name)
        if metadata is None:
            print(f"[{file_name}] file name does not match the expected pattern, skipped.")
            continue
        subject, hemisphere, stim_type, condition = metadata

        # --- Load data ---
        time, signals_raw, square_wave = load_signals(file_path)

        # --- Sampling frequency and filters ---
        fs = estimate_fs(time)
        signals_filt = apply_filters(
            signals_raw, fs, notch_freqs, notch_q, lowcut, highcut, order
        )

        # --- Detect stimulus onsets and compute MEP amplitudes ---
        rising_edges = detect_stimulus(square_wave)
        file_results, start_samples, end_samples = compute_mep_amplitudes(
            signals_filt, rising_edges, fs, window_start, window_end,
            muscle_names, {
                "subject": subject,
                "hemisphere": hemisphere,
                "type": stim_type,
                "condition": condition,
            }
        )
        results.extend(file_results)
        n_files += 1

        # --- Optional visual inspection ---
        if plot:
            plot_inspection(
                file_name, time, signals_raw, signals_filt, rising_edges,
                start_samples, end_samples, muscle_names
            )

    # --- Save all trial-by-trial results into a single CSV (optional) ---
    if export_data:
        output_path = os.path.join(folder, f"results_{folder_id}.csv")
        pd.DataFrame(results).to_csv(output_path, index=False)
        print(f"Saved to: {output_path}")
        return output_path

    print(f"Export disabled: processed {n_files} files, {len(results)} trials.")
    return None