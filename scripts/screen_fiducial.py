"""Check whether R-peak markers sit at a consistent point of the ECG waveform.

For each run, take the ECG value at each marked beat (1-40 Hz band, relative to the
local median) and report the share of beats on the minority side of zero. A detector
that switches between the R peak and the following trough gives a large minority share.
"""
import sys
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import signal

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import r_peaks  # noqa: E402
from bcg_eval_multi import r_peaks_pruned  # noqa: E402

DERIV = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected"
OUT = Path("reports/bcg_eval/fiducial_screen.csv")


def minority_share(ecg: np.ndarray, sf: float, peaks: np.ndarray) -> float:
    """Share of beats whose ECG value has the less common sign."""
    b, a = signal.butter(3, [1, 40], btype="band", fs=sf)
    x = signal.filtfilt(b, a, ecg)
    half = int(0.5 * sf)
    vals = np.array([x[p] - np.median(x[max(p - half, 0): p + half]) for p in peaks])
    pos = np.mean(vals > 0)
    return float(min(pos, 1 - pos))


def main() -> None:
    rows = []
    for fif in sorted(DERIV.glob("sub-*/*.fif")):
        raw = mne.io.read_raw_fif(fif, preload=True, verbose=False)
        sf = raw.info["sfreq"]
        ecg = raw.get_data(picks=["ECG"])[0]
        pb = np.asarray(r_peaks(ecg, sf), dtype=int)
        pp = np.asarray(r_peaks_pruned(ecg, sf), dtype=int)
        row = {"run": fif.name.split("_eeg")[0],
               "minority_besra": round(minority_share(ecg, sf, pb), 3),
               "minority_pruned": round(minority_share(ecg, sf, pp), 3)}
        print(row, flush=True)
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\nSaved {OUT} ({len(rows)} runs)")


if __name__ == "__main__":
    main()