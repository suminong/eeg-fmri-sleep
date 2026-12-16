"""Figure: the two R-peak failure modes of the besra detector, on the ECG.

(a) Inserted beats (sub-23 sleep run-6): the trough after each R-peak is also marked;
    pruning removes these marks.
(b) Mixed fiducial (sub-24 sleep run-5): single marks switch between the R-peak and the
    trough; RR intervals look normal, so pruning keeps them.
Each besra mark is classed by the sign of the 1-40 Hz ECG at the mark (relative to the
local median) and by whether pruning removed it. Saves reports/figures/failure_modes.png.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np
from scipy import signal

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import r_peaks  # noqa: E402
from bcg_eval_multi import r_peaks_pruned  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DERIV = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected"
OUT = ROOT / "reports/figures/failure_modes.png"
WIN_S = 10  # seconds shown per panel

PANELS = [
    ("sub-23_task-sleep_run-6", "removed",
     "Inserted beats: the trough after each R-peak is also marked (sub-23, sleep run 6)"),
    ("sub-24_task-sleep_run-5", "kept_trough",
     "Mixed fiducial: single marks switch between R-peak and trough (sub-24, sleep run 5)"),
]
STYLE = {  # class -> (marker, color, size, label)
    "r_peak": ("^", "#2166AC", 6, "Mark on R-peak"),
    "removed": ("x", "#C0392B", 7, "Mark on trough, removed by pruning"),
    "kept_trough": ("v", "#E08214", 6, "Mark on trough, kept by pruning"),
}


def classify(ecg: np.ndarray, sf: float, marks: np.ndarray, kept: np.ndarray) -> np.ndarray:
    """Class of each mark: r_peak (positive ECG), removed or kept_trough (negative ECG)."""
    b, a = signal.butter(3, [1, 40], btype="band", fs=sf)
    x = signal.filtfilt(b, a, ecg)
    half = int(0.5 * sf)
    sign = np.array([x[p] - np.median(x[max(p - half, 0): p + half]) for p in marks])
    # Orient so that the majority of marks counts as positive (the R-peak side)
    if np.mean(sign > 0) < 0.5:
        sign = -sign
    is_kept = np.isin(marks, kept)
    return np.where(sign > 0, "r_peak", np.where(is_kept, "kept_trough", "removed"))


def best_window(marks: np.ndarray, classes: np.ndarray, target: str, n: int) -> int:
    """Start sample of the window holding the most marks of the target class."""
    pts = marks[classes == target]
    if len(pts) == 0:
        return int(marks[0])
    counts = [np.sum((pts >= p) & (pts < p + n)) for p in pts]
    return max(int(pts[int(np.argmax(counts))] - 1.0 * (n / WIN_S)), 0)


def main() -> None:
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 3.9), sharex=True)

    for ax, (run, target, title), letter in zip(axes, PANELS, "ab"):
        fif = next((DERIV / run.split("_")[0]).glob(f"{run}_eeg*.fif"))
        raw = mne.io.read_raw_fif(fif, preload=True, verbose=False)
        sf = raw.info["sfreq"]
        ecg_v = raw.get_data(picks=["ECG"])[0]
        marks = np.asarray(r_peaks(ecg_v, sf), dtype=int)
        kept = np.asarray(r_peaks_pruned(ecg_v, sf), dtype=int)
        classes = classify(ecg_v, sf, marks, kept)
        ecg = ecg_v * 1e6

        n = int(WIN_S * sf)
        start = best_window(marks, classes, target, n)
        stop = min(start + n, len(ecg))
        t = (np.arange(start, stop) - start) / sf
        ax.plot(t, ecg[start:stop], lw=0.6, color="0.35")

        for cls, (mk, col, ms, lab) in STYLE.items():
            sel = marks[(classes == cls) & (marks >= start) & (marks < stop)]
            ax.plot((sel - start) / sf, ecg[sel], mk, color=col, ms=ms, mew=1.4, ls="none", label=lab)

        counts = {c: int(np.sum(classes == c)) for c in STYLE}
        print(f"{run}: {len(marks)} marks; R-peak {counts['r_peak']}, removed {counts['removed']}, "
              f"kept trough {counts['kept_trough']}; window {start / sf:.1f}-{stop / sf:.1f} s")

        ax.set_title(title)
        ax.set_ylabel("ECG (µV)")
        ax.margins(x=0.01, y=0.08)
        ax.text(-0.08, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

    axes[-1].set_xlabel("Time from window start (s)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.04), handletextpad=0.3)
    fig.tight_layout(rect=(0, 0.06, 1, 1))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=400, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()