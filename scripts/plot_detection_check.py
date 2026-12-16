"""Overlay besra-style, pruned and robust R-peaks on the ECG for selected runs.

pruned = besra's peaks with only inserted extra beats removed (a peak that splits one
normal interval into two short ones); kept beats keep their timing. Red lines mark the
removed beats. robust peaks are shown for reference. "short left" counts short intervals
that pruning did not explain, such as real beats marked at the wrong time.
For each run, the 20 s window with the most removed beats is plotted and saved to
reports/bcg_eval/detection_check/.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import r_peaks  # noqa: E402
from bcg_eval_multi import r_peaks_pruned, r_peaks_robust  # noqa: E402

DERIV = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected"
OUT = Path("reports/bcg_eval/detection_check")
WIN_S = 20
TOL_S = 0.04  # peaks closer than this count as the same beat

RUNS = sys.argv[1:] or [
    "sub-24_task-sleep_run-5", "sub-24_task-sleep_run-6", "sub-24_task-rest_run-2",
    "sub-19_task-rest_run-1", "sub-23_task-sleep_run-6", "sub-01_task-sleep_run-3",
]


def unmatched(p: np.ndarray, q: np.ndarray, tol: int) -> np.ndarray:
    """Peaks in p with no peak of q within tol samples."""
    if len(q) == 0:
        return p
    return p[[np.min(np.abs(q - x)) > tol for x in p]]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for run in RUNS:
        fif = next((DERIV / run.split("_")[0]).glob(f"{run}_eeg*.fif"))
        raw = mne.io.read_raw_fif(fif, preload=True, verbose=False)
        sf = raw.info["sfreq"]
        ecg_v = raw.get_data(picks=["ECG"])[0]          # volts, as the detectors expect
        pb = np.asarray(r_peaks(ecg_v, sf), dtype=int)
        pp = np.asarray(r_peaks_pruned(ecg_v, sf), dtype=int)
        pr = np.asarray(r_peaks_robust(ecg_v, sf), dtype=int)
        ecg = ecg_v * 1e6                                # microvolts for plotting

        removed = np.setdiff1d(pb, pp)                   # beats dropped by pruning
        tol = int(TOL_S * sf)
        shifted = len(unmatched(pr, pb, tol))            # robust beats not at any besra position

        # Short intervals that pruning did not explain (e.g., real beats marked at the wrong time)
        rr0 = np.diff(pb)
        typical = np.median(rr0[rr0 >= np.median(rr0)])
        left = int(np.sum(np.diff(pp) < 0.6 * typical))

        # Window with the most removed beats
        n = int(WIN_S * sf)
        if len(removed):
            counts = [np.sum((removed >= d) & (removed < d + n)) for d in removed]
            start = max(int(removed[int(np.argmax(counts))] - 2 * sf), 0)
        else:
            start = 0
        stop = min(start + n, len(ecg))
        t = np.arange(start, stop) / sf

        fig, ax = plt.subplots(figsize=(14, 4))
        ax.plot(t, ecg[start:stop], lw=0.6, color="0.3")
        for peaks, mk, col, ms, lab in [
            (pb, "v", "tab:orange", 8, f"besra ({len(pb)})"),
            (pp, "^", "tab:blue", 7, f"pruned ({len(pp)})"),
            (pr, "o", "tab:green", 3, f"robust ({len(pr)}, reference)"),
        ]:
            sel = peaks[(peaks >= start) & (peaks < stop)]
            ax.plot(sel / sf, ecg[sel], mk, color=col, ms=ms, label=lab, alpha=0.8, ls="none")
        sel = removed[(removed >= start) & (removed < stop)]
        ax.vlines(sel / sf, *ax.get_ylim(), color="red", lw=0.6, alpha=0.5)
        ax.set(title=f"{run}: {len(removed)} beats removed by pruning (red lines); "
                     f"{left} short intervals left; {shifted} robust beats at new positions",
               xlabel="Time (s)", ylabel="ECG (uV)")
        ax.legend(loc="upper right", fontsize=8)
        fig.tight_layout()
        fig.savefig(OUT / f"{run}.png", dpi=120)
        plt.close(fig)
        print(f"{run}: besra {len(pb)}, pruned {len(pp)} (removed {len(removed)}), "
              f"short left {left}, robust {len(pr)} (at new positions {shifted}), "
              f"pruned subset of besra: {set(pp) <= set(pb)}")


if __name__ == "__main__":
    main()