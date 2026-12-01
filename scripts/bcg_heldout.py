"""Held-out evaluation of pulse (BCG) artifact correction.

Templates are built from even-numbered heartbeats only and evaluated on
odd-numbered heartbeats, which the template never saw. Compared with the
usual in-sample evaluation, where the same beats build and test the template.

Run in the 'besra' environment: it uses besra's refined R-peak detector so
peaks match their pipeline.
"""
import argparse
import sys
from pathlib import Path

import mne
import numpy as np
import pandas as pd

BESRA = Path.home() / "Projects/besra-sleep-eeg-fmri"
sys.path.insert(0, str(BESRA / "src" / "preprocessing"))
sys.path.insert(0, str(BESRA))
try:
    from src.preprocessing.mr_artifacts import r_peaks
except ImportError:
    from mr_artifacts import r_peaks

SEED = 0


def build_templates(segs: np.ndarray, beats: np.ndarray, sources: np.ndarray, window: int) -> np.ndarray:
    """For each beat, average the `window` nearest source beats (sorted beat indices)."""
    out = np.empty((len(beats), segs.shape[1]))
    half = window // 2
    for k, i in enumerate(beats):
        pos = np.searchsorted(sources, i)
        lo = max(0, min(pos - half, len(sources) - window))
        hi = min(len(sources), lo + window)
        out[k] = segs[sources[lo:hi]].mean(axis=0)
    return out


def correct(x: np.ndarray, peaks: np.ndarray, a: int, b: int, sources: np.ndarray, window: int) -> np.ndarray:
    """Subtract a template at every beat; templates come only from `sources`."""
    segs = np.stack([x[p + a: p + b] for p in peaks])
    templ = build_templates(segs, np.arange(len(peaks)), sources, window)
    xc = x.copy()
    for p, t in zip(peaks, templ):
        xc[p + a: p + b] -= t
    return xc


POST = (0.04, 0.32)   # seconds after the R-peak where the pulse artifact peaks
PRE = (-0.18, -0.02)  # quieter window just before the R-peak


def metrics(x: np.ndarray, peaks: np.ndarray, eval_idx: np.ndarray, a: int, b: int, sf: float, rng) -> dict:
    """Average waveform size, and post- vs pre-R-peak signal size (with a random-time control)."""
    t = np.arange(a, b) / sf
    post = (t >= POST[0]) & (t <= POST[1])
    pre = (t >= PRE[0]) & (t <= PRE[1])
    rms = lambda s: float(np.sqrt(np.mean(s ** 2)))

    locked = np.stack([x[peaks[i] + a: peaks[i] + b] for i in eval_idx])
    starts = rng.integers(-a, len(x) - b, size=len(eval_idx))
    control = np.stack([x[s + a: s + b] for s in starts])

    avg = locked.mean(axis=0)
    return {"avg_p2p_uv": float(avg.max() - avg.min()),
            "post_pre_ratio": rms(locked[:, post]) / rms(locked[:, pre]),
            "control_post_pre": rms(control[:, post]) / rms(control[:, pre])}


def evaluate_channel(x, peaks, a, b, sf, window, heldout_window, rng) -> list[dict]:
    """Before correction, in-sample correction, and held-out correction for one channel."""
    all_idx = np.arange(len(peaks))
    train, test = all_idx[0::2], all_idx[1::2]
    rows = [{"condition": "before correction (test beats)", **metrics(x, peaks, test, a, b, sf, rng)}]

    xc_in = correct(x, peaks, a, b, all_idx, window)
    rows.append({"condition": "in-sample (same beats build and test)",
                 **metrics(xc_in, peaks, all_idx, a, b, sf, rng)})

    xc_out = correct(x, peaks, a, b, train, heldout_window)
    rows.append({"condition": f"held-out (train even, test odd, {heldout_window} beats)",
                 **metrics(xc_out, peaks, test, a, b, sf, rng)})
    return rows

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("fif", type=Path, help="gradient-corrected EEG, 250 Hz")
    parser.add_argument("--window", type=int, default=21, help="beats per template")
    parser.add_argument("--heldout-window", type=int, default=None,
                        help="even beats per held-out template; default covers the same time span as --window")
    parser.add_argument("--channel", default="O1")
    parser.add_argument("--out", type=Path, default=Path("reports/bcg_heldout"))
    args = parser.parse_args()
    if args.heldout_window is None:
        args.heldout_window = args.window // 2 + 1   # 21 -> 11: same span of beats as in-sample
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    raw = mne.io.read_raw_fif(args.fif, preload=True, verbose="error")
    raw.set_channel_types({c: t for c, t in {"ECG": "ecg", "EOG": "eog"}.items() if c in raw.ch_names})
    sf = raw.info["sfreq"]

    peaks = np.asarray(r_peaks(raw.get_data(picks=["ECG"])[0], sf), dtype=int)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))   # one RR interval per beat
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]
    print(f"{len(peaks)} beats, median RR {rr * 1000:.0f} ms, segment {a / sf * 1000:.0f} to {b / sf * 1000:.0f} ms\n")

    eeg_names = [raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True)]
    data = raw.get_data(picks=eeg_names) * 1e6  # volts to microvolts

    # One channel in detail, then the median across all EEG channels
    x = data[eeg_names.index(args.channel)]
    detail = pd.DataFrame(evaluate_channel(x, peaks, a, b, sf, args.window, args.heldout_window, rng))
    print(f"Channel {args.channel}")
    print(detail.round(3).to_string(index=False))

    per_ch = []
    for name, ch in zip(eeg_names, data):
        for row in evaluate_channel(ch, peaks, a, b, sf, args.window, args.heldout_window, rng):
            per_ch.append({"channel": name, **row})
    per_ch = pd.DataFrame(per_ch)
    summary = per_ch.groupby("condition", sort=False)[["avg_p2p_uv", "post_pre_ratio", "control_post_pre"]].median()
    print("\nMedian across EEG channels")
    print(summary.round(3).to_string())

    detail.to_csv(args.out / f"detail_{args.channel}.csv", index=False)
    per_ch.to_csv(args.out / "per_channel.csv", index=False)
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()