"""Screen R-peak detection quality for every gradient-corrected run.

For each run, compare the besra-style detector (r_peaks) with the robust
detector (r_peaks_robust) and count physiologically implausible RR intervals
in the besra-style peaks. The short-interval count is computed from the
besra-style peaks alone, so it serves as a detection-error label that does
not depend on the robust detector.
"""
import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd

from bcg_heldout import r_peaks
from bcg_eval_multi import r_peaks_robust

DERIV = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected"
OUT = Path("reports/bcg_eval/detection_screen.csv")
SHORT_FRAC = 0.6        # RR shorter than this fraction of typical RR is implausible
ERROR_THRESHOLD = 0.05  # label a run as a detection error above this short fraction


def typical_rr(rr: np.ndarray) -> float:
    """Median of the longer half of intervals; stable even if many beats are spurious."""
    return float(np.median(np.sort(rr)[len(rr) // 2:]))


def screen_file(fif: Path) -> dict:
    raw = mne.io.read_raw_fif(fif, preload=True, verbose=False)
    sf = raw.info["sfreq"]
    ecg = raw.get_data(picks=["ECG"])[0]
    dur_s = raw.n_times / sf

    p_besra = np.asarray(r_peaks(ecg, sf), dtype=int)
    p_robust = np.asarray(r_peaks_robust(ecg, sf), dtype=int)

    rr_b = np.diff(p_besra) / sf
    rr_r = np.diff(p_robust) / sf
    ref = typical_rr(rr_b)
    n_short = int((rr_b < SHORT_FRAC * ref).sum())
    frac_short = n_short / max(len(rr_b), 1)

    stem = fif.name.split("_eeg")[0]
    return {
        "file": stem,
        "subject": stem.split("_")[0],
        "task": stem.split("_")[1].replace("task-", ""),
        "duration_min": round(dur_s / 60, 2),
        "n_besra": len(p_besra),
        "n_robust": len(p_robust),
        "extra_beats": len(p_besra) - len(p_robust),
        "hr_besra_bpm": round(60 * len(p_besra) / dur_s, 1),
        "hr_robust_bpm": round(60 / np.median(rr_r), 1),
        "rr_cv_robust": round(float(np.std(rr_r) / np.mean(rr_r)), 3),
        "n_short": n_short,
        "frac_short": round(frac_short, 3),
        "detection_error": frac_short > ERROR_THRESHOLD,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--subjects", nargs="*", help="e.g. 04 09 23; default: all")
    args = parser.parse_args()

    subs = [f"sub-{s}" for s in args.subjects] if args.subjects else None
    files = sorted(f for f in DERIV.glob("sub-*/*.fif")
                   if subs is None or f.parent.name in subs)

    rows = []
    for f in files:
        try:
            row = screen_file(f)
        except Exception as e:  # keep going; record the failure
            row = {"file": f.name.split("_eeg")[0], "error": repr(e)}
        print(row)
        rows.append(row)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\nSaved {OUT} ({len(rows)} runs)")


if __name__ == "__main__":
    main()