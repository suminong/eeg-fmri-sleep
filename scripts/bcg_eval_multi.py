"""Compare BCG correction evaluations across runs: standard, leave-one-out, even/odd, and a noise floor.

All conditions are evaluated on the same odd-numbered beats.
- standard: template from the 21 nearest beats, including the evaluated beat (usual AAS)
- loo: template from the 20 nearest beats, excluding only the evaluated beat
- even_odd: template from even beats only (11 nearest), evaluated on odd beats
- noise_floor: average of the same number of random, non-heartbeat-locked segments,
  repeated many times, on the even/odd-corrected signal

Run in the 'besra' environment (uses besra's R-peak detector through bcg_heldout.py).
"""
import argparse
import sys
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import signal


def r_peaks_robust(ecg: np.ndarray, sf: float, n_iter: int = 2) -> np.ndarray:
    """besra's refined detector, but the minimum beat gap comes from the detected intervals.

    Same filtering, polarity and energy steps as besra. The first pass uses besra's peaks;
    each later pass sets the gap to 0.6 x the median of the longer half of intervals,
    which extra beats cannot shorten.
    """
    b, a = signal.butter(3, [8, 25], btype="band", fs=sf)
    x = signal.filtfilt(b, a, ecg)
    if np.abs(np.percentile(x, 0.5)) > np.abs(np.percentile(x, 99.5)):
        x = -x
    energy = np.clip(x, 0, None) ** 2
    height = np.percentile(energy, 99) * 0.25

    peaks = np.asarray(r_peaks(ecg, sf), dtype=int)
    for _ in range(n_iter):
        rr = np.diff(peaks) / sf
        typical = np.median(rr[rr >= np.median(rr)])
        peaks, _ = signal.find_peaks(energy, height=height, distance=int(0.6 * typical * sf))
    return peaks

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import correct, r_peaks  # noqa: E402

N_FLOOR_REPEATS = 200
SEED = 0


def loo_correct(x: np.ndarray, peaks: np.ndarray, a: int, b: int, window: int) -> np.ndarray:
    """Subtract, at each beat, the mean of its `window` nearest other beats (itself excluded)."""
    segs = np.stack([x[p + a: p + b] for p in peaks])
    n, half = len(peaks), window // 2
    xc = x.copy()
    for k, p in enumerate(peaks):
        lo = min(max(0, k - half), max(0, n - window - 1))
        idx = [i for i in range(lo, min(n, lo + window + 1)) if i != k][:window]
        xc[p + a: p + b] -= segs[idx].mean(axis=0)
    return xc

def adaptive_correct(x: np.ndarray, peaks: np.ndarray, a: int, window: int) -> np.ndarray:
    """AAS with each beat's segment running only up to the next beat (no overlap, no gaps).

    Templates are built from long segments (95th percentile RR) so long intervals are covered;
    each beat subtracts only the part of its template that belongs to its own interval.
    """
    rr = np.diff(peaks)
    length = int(np.percentile(rr, 95))
    ok = (peaks + a >= 0) & (peaks + a + length <= len(x))
    p_ok = peaks[ok]
    segs = np.stack([x[p + a: p + a + length] for p in p_ok])

    own = np.append(np.diff(p_ok), length)          # samples until the next beat
    own = np.minimum(own, length)
    n, half = len(p_ok), window // 2
    xc = x.copy()
    for k, p in enumerate(p_ok):
        lo = min(max(0, k - half), max(0, n - window))
        tmpl = segs[lo: lo + window].mean(axis=0)
        xc[p + a: p + a + own[k]] -= tmpl[: own[k]]
    return xc


def locked_p2p(x: np.ndarray, starts: np.ndarray, length: int) -> float:
    """Peak-to-peak of the average of segments starting at `starts`."""
    avg = np.stack([x[s: s + length] for s in starts]).mean(axis=0)
    return float(avg.max() - avg.min())

def sham_peaks(peaks: np.ndarray, a: int, b: int, n_samples: int, rng) -> np.ndarray:
    """Fake beats: same count and interval distribution, but not locked to the heart."""
    rr = rng.permutation(np.diff(peaks))
    start = rng.integers(-a, -a + rr.max())
    fake = start + np.concatenate([[0], np.cumsum(rr)])
    return fake[(fake + a >= 0) & (fake + b <= n_samples)]


def conditions(x, peaks, a, b, window) -> dict:
    """standard, loo, even_odd and adaptive residuals, evaluated on odd beats."""
    all_idx = np.arange(len(peaks))
    train, test = all_idx[0::2], all_idx[1::2]
    length, starts = b - a, peaks[test] + a
    return {"standard": locked_p2p(correct(x, peaks, a, b, all_idx, window), starts, length),
            "loo": locked_p2p(loo_correct(x, peaks, a, b, window - 1), starts, length),
            "even_odd": locked_p2p(correct(x, peaks, a, b, train, window // 2 + 1), starts, length),
            "adaptive": locked_p2p(adaptive_correct(x, peaks, a, window), starts, length)}


def evaluate_channel(x, peaks, a, b, window, rng, n_sham) -> dict:
    """Real-beat conditions, and the same conditions on sham beats as a null."""
    test_starts = peaks[1::2] + a
    out = {"before": locked_p2p(x, test_starts, b - a), **conditions(x, peaks, a, b, window)}

    # Null: sham beats on the BCG-cleaned signal, so only background EEG remains
    x_clean = correct(x, peaks, a, b, np.arange(len(peaks)), window)
    sham = [conditions(x_clean, sham_peaks(peaks, a, b, len(x), rng), a, b, window) for _ in range(n_sham)]
    for key in ("standard", "loo", "even_odd", "adaptive"):
        vals = [s[key] for s in sham]
        out[f"sham_{key}_med"] = float(np.median(vals))
        out[f"sham_{key}_95"] = float(np.percentile(vals, 95))
    return out

def evaluate_file(fif: Path, window: int, channel: str, exclude: list[str], rng, n_sham: int,
                  robust: bool) -> list[dict]:
    raw = mne.io.read_raw_fif(fif, preload=True, verbose="error")
    raw.set_channel_types({c: t for c, t in {"ECG": "ecg", "EOG": "eog"}.items() if c in raw.ch_names})
    sf = raw.info["sfreq"]
    detector = r_peaks_robust if robust else r_peaks
    peaks = np.asarray(detector(raw.get_data(picks=["ECG"])[0], sf), dtype=int)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]

    names = [c for c in raw.copy().pick("eeg").ch_names if c not in exclude]
    data = raw.get_data(picks=names) * 1e6  # volts to microvolts

    per_ch = pd.DataFrame([evaluate_channel(ch, peaks, a, b, window, rng, n_sham) for ch in data], index=names)
    rows = []
    for label, values in (("O1" if channel == "O1" else channel, per_ch.loc[channel]),
                          ("median_channels", per_ch.median())):
        rows.append({"file": fif.name, "scope": label, "n_beats": len(peaks),
                     "n_eval": len(peaks) // 2, **values.round(2).to_dict()})
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("fifs", type=Path, nargs="+", help="gradient-corrected EEG files, 250 Hz")
    parser.add_argument("--window", type=int, default=21)
    parser.add_argument("--channel", default="O1")
    parser.add_argument("--exclude", nargs="*", default=[], help="bad channels to drop, e.g. T8")
    parser.add_argument("--out", type=Path, default=Path("reports/bcg_eval/summary.csv"))
    parser.add_argument("--n-sham", type=int, default=10, help="sham repeats per channel")
    parser.add_argument("--robust", action="store_true", help="use the interval-based minimum gap")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for f in args.fifs:
        print(f"Processing {f.name} ...")
        rows += evaluate_file(f, args.window, args.channel, args.exclude, rng, args.n_sham, args.robust)
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print("\n" + df.to_string(index=False))
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()