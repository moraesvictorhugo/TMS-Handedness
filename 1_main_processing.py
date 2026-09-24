import os
from processing_functions import run

# === CONFIG ===
FOLDER = os.path.expanduser("~/pCloudDrive/pCloud Sync/Archive/Professional/MS EEFD-UFRJ/Experimentos/Arquivos convertidos para análise/07")
EXPORT_DATA = False  
PLOT = True  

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

if __name__ == "__main__":
    run(
        folder=FOLDER,
        export_data=EXPORT_DATA,
        plot=PLOT,
        muscle_names=MUSCLE_NAMES,
        notch_freqs=NOTCH_FREQS,
        notch_q=NOTCH_Q,
        lowcut=LOWCUT,
        highcut=HIGHCUT,
        order=ORDER,
        window_start=WINDOW_START,
        window_end=WINDOW_END,
    )