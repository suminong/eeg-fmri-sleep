"""Plot heartbeat-locked averages before BCG correction, after in-sample correction,
and after held-out correction, on the same held-out beats.

All three lines are averaged over the odd-numbered beats, so the only difference
between the two corrected lines is which beats built the template:
in-sample uses every beat (odd beats included), held-out uses even beats only.

Run in the 'besra' environment (uses besra's R-peak detector via bcg_heldout.py).
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from bcg_heldout import correct, r_peaks  # noqa: E402  (same functions as the evaluation)


def locked_average(x: np.ndarray, peaks: np.ndarray, idx: np.ndarray, a: int, b: int) -> np.ndarray:
    """Average of heartbeat-locked segments (one RR long) at the chosen beats."""
    return np.stack([x[peaks[i] + a: peaks[i] + b] for i in idx]).mean(axis=0)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("fif", type=Path, help="gradient-corrected EEG, 250 Hz")
    parser.add_argument("--channel", default="O1")
    parser.add_argument("--window", type=int, default=21, help="beats per in-sample template")
    parser.add_argument("--out", type=Path, default=Path("reports/bcg_heldout"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    heldout_window = args.window // 2 + 1  # same span of beats as in-sample

    raw = mne.io.read_raw_fif(args.fif, preload=True, verbose="error")
    raw.set_channel_types({c: t for c, t in {"ECG": "ecg", "EOG": "eog"}.items() if c in raw.ch_names})
    sf = raw.info["sfreq"]

    peaks = np.asarray(r_peaks(raw.get_data(picks=["ECG"])[0], sf), dtype=int)
    rr = np.median(np.diff(peaks)) / sf
    a, b = -int(round(0.25 * rr * sf)), int(round(0.75 * rr * sf))
    peaks = peaks[(peaks + a >= 0) & (peaks + b <= raw.n_times)]

    all_idx = np.arange(len(peaks))
    train, test = all_idx[0::2], all_idx[1::2]
    x = raw.get_data(picks=[args.channel])[0] * 1e6  # volts to microvolts

    before = locked_average(x, peaks, test, a, b)
    in_sample = locked_average(correct(x, peaks, a, b, all_idx, args.window), peaks, test, a, b)
    held_out = locked_average(correct(x, peaks, a, b, train, heldout_window), peaks, test, a, b)

    t = np.arange(a, b) / sf * 1000  # ms from R-peak
    p2p = lambda y: y.max() - y.min()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.2))

    # Left: full scale, shows how large the artifact is before correction
    ax1.plot(t, before, color="#B03060", lw=1.4, label=f"before correction ({p2p(before):.1f} uV)")
    ax1.plot(t, in_sample, color="#1F3A93", lw=1.4, label=f"in-sample ({p2p(in_sample):.1f} uV)")
    ax1.plot(t, held_out, color="#2E8B57", lw=1.4, label=f"held-out ({p2p(held_out):.1f} uV)")
    ax1.set(title=f"{args.channel}: heartbeat-locked average, {len(test)} held-out beats",
            xlabel="Time from R-peak (ms)", ylabel="uV")

    # Right: zoom on the two corrected lines, where the difference is visible
    ax2.plot(t, in_sample, color="#1F3A93", lw=1.4, label=f"in-sample: template saw these beats ({p2p(in_sample):.1f} uV)")
    ax2.plot(t, held_out, color="#2E8B57", lw=1.4, label=f"held-out: template never saw them ({p2p(held_out):.1f} uV)")
    ax2.set(title="After correction (zoomed)", xlabel="Time from R-peak (ms)", ylabel="uV")

    for ax in (ax1, ax2):
        ax.axvline(0, color="grey", ls=":", lw=0.8)
        ax.axhline(0, color="grey", lw=0.5)
        ax.legend(fontsize=8, loc="upper right")
        ax.grid(alpha=0.3)

    fig.suptitle("Evaluating on the beats used to build the template makes BCG correction look better",
                 fontsize=11)
    fig.tight_layout()
    path = args.out / f"heartbeat_locked_{args.channel}.png"
    fig.savefig(path, dpi=130)

    print(f"{len(peaks)} beats; evaluated on {len(test)} odd beats")
    print(f"peak-to-peak: before {p2p(before):.1f}, in-sample {p2p(in_sample):.1f}, "
          f"held-out {p2p(held_out):.1f} uV")
    print(f"Saved {path}")


if __name__ == "__main__":
    main()