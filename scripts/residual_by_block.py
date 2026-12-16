# Note: invalid design (evaluates on beats used for the template); kept for reference.
"""Heartbeat-locked residual within each fifth of a run, to see whether residual is episodic."""
import sys
from pathlib import Path

import mne
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from bcg_eval_multi import correct, locked_p2p, r_peaks_robust  # noqa: E402

ROOT = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected/sub-23"
RUNS = ["sleep_run-2", "rest_run-2", "sleep_run-4", "sleep_run-6", "sleep_run-8"]
N_BLOCKS = 5

for r in RUNS:
    raw = mne.io.read_raw_fif(ROOT / f"sub-23_task-{r}_eeg_desc-gac_raw.fif", preload=True, verbose="error")
    sf = raw.info["sfreq"]
    peaks = r_peaks_robust(raw.get_data(picks=["ECG"])[0], sf)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]

    x = raw.get_data(picks=["O1"])[0] * 1e6  # volts to microvolts
    xc = correct(x, peaks, a, b, np.arange(len(peaks)), 21)

    # Same number of beats per block, so blocks are comparable
    blocks = np.array_split(np.arange(len(peaks)), N_BLOCKS)
    vals = [locked_p2p(xc, peaks[blk] + a, b - a) for blk in blocks]
    starts = [int(peaks[blk[0]] / sf) for blk in blocks]
    print(f"{r:12s} " + "  ".join(f"{t:4d}s:{v:5.1f}" for t, v in zip(starts, vals)))