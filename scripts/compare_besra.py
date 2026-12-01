"""Compare our gradient-corrected EEG with the besra pipeline output on the same run.

Both recordings are aligned to the first R128 trigger, resampled if needed,
and summarized with the same metrics on the same 60-s window.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np
import pandas as pd
from mne.time_frequency import psd_array_welch

SLICE_HZ = 35 / 2.1
SFREQ = 250.0
QC_CHANNEL = "Oz"
BANDS = {"delta": (0.5, 4), "theta": (4, 8), "alpha": (8, 12),
         "sigma": (12, 16), "beta": (16, 30)}


def load(path: Path, first_r128_sec: float, scan_sec: float) -> mne.io.BaseRaw:
    """Load any MNE-readable file and crop it to the scan window."""
    raw = mne.io.read_raw(path, preload=True, verbose="error")
    raw.set_channel_types({ch: t for ch, t in [("EOG", "eog"), ("ECG", "ecg")]
                           if ch in raw.ch_names})
    if raw.info["sfreq"] != SFREQ:
        raw.resample(SFREQ, verbose="error")

    # If the file is longer than the scan, assume it starts at recording onset
    if raw.times[-1] > scan_sec + 5:
        raw.crop(tmin=first_r128_sec, tmax=first_r128_sec + scan_sec)
    return raw


def slice_peak_ratio(psd, freqs) -> float:
    """Power at the slice frequency relative to neighboring bins (1 = no peak)."""
    peak = psd[np.argmin(np.abs(freqs - SLICE_HZ))]
    near = (np.abs(freqs - SLICE_HZ) > 0.5) & (np.abs(freqs - SLICE_HZ) < 2.0)
    return float(peak / np.median(psd[near]))


def summarize(raw: mne.io.BaseRaw, label: str, tmin: float) -> tuple[dict, tuple]:
    """Same metrics for any recording on the same 60-s window."""
    eeg = raw.get_data(picks="eeg", tmin=tmin, tmax=tmin + 60) * 1e6
    oz = raw.get_data(picks=[QC_CHANNEL], tmin=tmin, tmax=tmin + 60)[0] * 1e6
    psd, freqs = psd_array_welch(oz, SFREQ, fmin=0.5, fmax=45, n_fft=int(4 * SFREQ),
                                 verbose="error")

    row = {"version": label,
           "median_channel_sd_uv": round(float(np.median(eeg.std(axis=1))), 1),
           "slice_peak_ratio_oz": round(slice_peak_ratio(psd, freqs), 2)}
    for name, (lo, hi) in BANDS.items():
        mask = (freqs >= lo) & (freqs < hi)
        row[f"{name}_power_oz"] = round(float(psd[mask].mean()), 2)
    return row, (freqs, psd)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ours", type=Path, required=True)
    parser.add_argument("--theirs", type=Path, required=True)
    parser.add_argument("--first-r128-sec", type=float, default=24.52)  # sub-01 sleep run-1
    parser.add_argument("--scan-sec", type=float, default=429 * 2.1)
    parser.add_argument("--out", type=Path, default=Path("reports/compare_besra"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    ours = load(args.ours, args.first_r128_sec, args.scan_sec)
    theirs = load(args.theirs, args.first_r128_sec, args.scan_sec)

    # Our data re-referenced to linked mastoids, to match their reference
    ours_lm = ours.copy().set_eeg_reference(["TP9", "TP10"], verbose="error")

    tmin = args.scan_sec / 2 - 30  # middle 60 s of the scan
    rows, spectra = [], {}
    for label, raw in [("ours", ours), ("ours_linked_mastoids", ours_lm), ("besra", theirs)]:
        row, spec = summarize(raw, label, tmin)
        rows.append(row)
        spectra[label] = spec

    table = pd.DataFrame(rows)
    table.to_csv(args.out / "metrics.csv", index=False)
    print(table.to_string(index=False))

    fig, ax = plt.subplots(figsize=(8, 4))
    for label, (freqs, psd) in spectra.items():
        ax.semilogy(freqs, psd, label=label)
    ax.axvline(SLICE_HZ, color="grey", ls=":", lw=0.8)
    ax.set(xlabel="Frequency (Hz)", ylabel="PSD (uV^2/Hz)", title=f"{QC_CHANNEL}, middle 60 s")
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.out / "psd_overlay.png", dpi=120)
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()