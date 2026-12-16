"""Compare BCG correction evaluations across runs, with a sham-beat null.

Default mode: all conditions are evaluated on the same odd-numbered beats.
- standard: template from the 21 nearest beats, including the evaluated beat (usual AAS)
- loo: template from the 20 nearest beats, excluding only the evaluated beat
- even_odd: template from even beats only (11 nearest), evaluated on odd beats
- adaptive: AAS with each beat's segment cut at the next beat
Each condition is also computed on sham beats (shuffled RR intervals, random start)
on the BCG-cleaned signal, giving a null distribution (median and 95th percentile).

--standard-only: only the standard condition, evaluated on odd and on even beats
and averaged, so the metric does not jump when one beat is added or removed
upstream (every later beat would switch parity). The sham null uses the same metric.

R-peaks (choose one):
- default: besra's detector (via bcg_heldout.py)
- --robust: re-detect peaks with an interval-based minimum gap (also moves kept beats)
- --pruned: besra's peaks with only the implausibly early beats removed (kept beats
  keep their exact timing), so the comparison with besra isolates the extra beats
"""
import argparse
import sys
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import signal

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import correct, r_peaks  # noqa: E402

SEED = 0
STANDARD_ONLY = False  # set from --standard-only in main()
PRUNED = False         # set from --pruned in main()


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


def r_peaks_pruned(ecg: np.ndarray, sf: float, n_iter: int = 5, tol: float = 0.25) -> np.ndarray:
    """besra's peaks with inserted extra beats removed; kept beats keep their exact timing.

    A peak counts as an inserted extra beat when an adjacent interval is shorter than
    0.6 x the typical RR and the two intervals around the peak add up to within +-25%
    of the typical RR (one normal interval split in two). Short intervals that do not fit
    this pattern, such as a real beat marked at the wrong time (a short interval followed
    by a long one), are left alone.
    """
    peaks = np.asarray(r_peaks(ecg, sf), dtype=int)
    rr0 = np.diff(peaks)
    typical = np.median(rr0[rr0 >= np.median(rr0)])  # fixed from besra's peaks

    for _ in range(n_iter):
        rr = np.diff(peaks)
        drop = set()
        for i in np.where(rr < 0.6 * typical)[0]:
            # Candidate extra beat: peak i+1 or peak i; keep the one whose removal
            # leaves an interval closest to the typical RR
            best, best_err = None, tol
            for j in (i + 1, i):
                if j <= 0 or j >= len(peaks) - 1 or {j - 1, j, j + 1} & drop:
                    continue
                err = abs((peaks[j + 1] - peaks[j - 1]) / typical - 1)
                if err < best_err:
                    best, best_err = j, err
            if best is not None:
                drop.add(best)
        if not drop:
            break
        peaks = np.delete(peaks, sorted(drop))
    return peaks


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


def both_parities(x: np.ndarray, peaks: np.ndarray, a: int, b: int) -> tuple[float, float]:
    """Heartbeat-locked peak-to-peak on odd beats and on even beats."""
    length = b - a
    odd = locked_p2p(x, peaks[1::2] + a, length)
    even = locked_p2p(x, peaks[0::2] + a, length)
    return odd, even


def standard_both_parities(x: np.ndarray, peaks: np.ndarray, a: int, b: int, window: int) -> dict:
    """In-sample AAS residual evaluated on odd and on even beats, then averaged."""
    clean = correct(x, peaks, a, b, np.arange(len(peaks)), window)
    odd, even = both_parities(clean, peaks, a, b)
    return {"standard": (odd + even) / 2, "standard_odd": odd, "standard_even": even}


def evaluate_channel_std(x, peaks, a, b, window, rng, n_sham) -> dict:
    """Standard condition only (both parities), with a sham null computed the same way."""
    out = {"before": float(np.mean(both_parities(x, peaks, a, b)))}
    out.update(standard_both_parities(x, peaks, a, b, window))

    # Null: sham beats on the BCG-cleaned signal, so only background EEG remains
    x_clean = correct(x, peaks, a, b, np.arange(len(peaks)), window)
    sham = [standard_both_parities(x_clean, sham_peaks(peaks, a, b, len(x), rng), a, b, window)["standard"]
            for _ in range(n_sham)]
    out["sham_standard_med"] = float(np.median(sham))
    out["sham_standard_95"] = float(np.percentile(sham, 95))
    return out


def evaluate_channel(x, peaks, a, b, window, rng, n_sham) -> dict:
    """Real-beat conditions, and the same conditions on sham beats as a null."""
    if STANDARD_ONLY:
        return evaluate_channel_std(x, peaks, a, b, window, rng, n_sham)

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
    detector = r_peaks_pruned if PRUNED else (r_peaks_robust if robust else r_peaks)
    peaks = np.asarray(detector(raw.get_data(picks=["ECG"])[0], sf), dtype=int)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]

    names = [c for c in raw.copy().pick("eeg").ch_names if c not in exclude]
    data = raw.get_data(picks=names) * 1e6  # volts to microvolts

    per_ch = pd.DataFrame([evaluate_channel(ch, peaks, a, b, window, rng, n_sham) for ch in data], index=names)
    rows = []
    for label, values in ((channel, per_ch.loc[channel]), ("median_channels", per_ch.median())):
        rows.append({"file": fif.name, "scope": label, "n_beats": len(peaks),
                     "n_eval": len(peaks) // 2, **values.round(2).to_dict()})
    return rows


def main() -> None:
    global STANDARD_ONLY, PRUNED
    parser = argparse.ArgumentParser()
    parser.add_argument("fifs", type=Path, nargs="+", help="gradient-corrected EEG files, 250 Hz")
    parser.add_argument("--window", type=int, default=21)
    parser.add_argument("--channel", default="O1")
    parser.add_argument("--exclude", nargs="*", default=[], help="bad channels to drop, e.g. T8")
    parser.add_argument("--out", type=Path, default=Path("reports/bcg_eval/summary.csv"))
    parser.add_argument("--n-sham", type=int, default=10, help="sham repeats per channel")
    parser.add_argument("--robust", action="store_true", help="use the interval-based minimum gap")
    parser.add_argument("--pruned", action="store_true",
                        help="besra's peaks with only the implausibly early beats removed")
    parser.add_argument("--standard-only", action="store_true",
                        help="standard condition only, evaluated on both parities and averaged")
    args = parser.parse_args()
    if args.robust and args.pruned:
        parser.error("choose one of --robust and --pruned")
    STANDARD_ONLY = args.standard_only
    PRUNED = args.pruned
    args.out.parent.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for f in args.fifs:
        print(f"Processing {f.name} ...", flush=True)
        rows += evaluate_file(f, args.window, args.channel, args.exclude, rng, args.n_sham, args.robust)
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print("\n" + df.to_string(index=False))
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()