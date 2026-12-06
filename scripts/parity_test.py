"""Is the odd/even beat difference special, or would any balanced split show it?

For each run, compares the heartbeat-locked difference between odd and even beats
with a pair-swap null: within each consecutive pair of beats, which one goes to group A
is chosen at random. The null keeps the real beats and the time balance of the odd/even
split, so it includes beat-to-beat variability of the artifact itself.
"""
import sys
from pathlib import Path

import mne
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from bcg_eval_multi import r_peaks_robust  # noqa: E402

DERIV = Path.home() / "Desktop/OpenNeuro/derivatives/gradient_corrected"
FILES = sorted((DERIV / "sub-23").glob("*.fif")) + [DERIV / "sub-01/sub-01_task-sleep_run-1_eeg_desc-gac_raw.fif"]
N_NULL = 200
rng = np.random.default_rng(0)


def p2p_diff(segs: np.ndarray, in_a: np.ndarray) -> float:
    """Peak-to-peak of (mean of group A) minus (mean of group B)."""
    d = segs[in_a].mean(axis=0) - segs[~in_a].mean(axis=0)
    return float(d.max() - d.min())


for f in FILES:
    raw = mne.io.read_raw_fif(f, preload=True, verbose="error")
    r = f.name.split("_eeg")[0]
    sf = raw.info["sfreq"]
    peaks = r_peaks_robust(raw.get_data(picks=["ECG"])[0], sf)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]
    peaks = peaks[: len(peaks) // 2 * 2]  # even count, so every beat has a pair

    # Gradient-only signal: the mean artifact cancels in a difference of two group means
    x = raw.get_data(picks=["O1"])[0] * 1e6
    segs = np.stack([x[p + a: p + b] for p in peaks])

    parity = np.arange(len(peaks)) % 2 == 1  # odd beats in group A
    real = p2p_diff(segs, parity)

    null = []
    for _ in range(N_NULL):
        flip = rng.integers(0, 2, size=len(peaks) // 2).astype(bool)
        in_a = parity.copy().reshape(-1, 2)
        in_a[flip] = in_a[flip][:, ::-1]  # swap the pair's assignment
        null.append(p2p_diff(segs, in_a.reshape(-1)))
    null = np.array(null)

    print(f"{r:28s} odd-even {real:6.2f}   pair-swap null median {np.median(null):6.2f}  "
          f"95% {np.percentile(null, 95):6.2f}   percentile of real: {np.mean(null < real):.0%}")