"""Measure pulse-artifact size with two R-peak detectors on two pipelines' outputs.

Uses besra's own detectors (r_peaks: refined, used for their BCG correction;
r_peaks_mne: MNE default) so both files are evaluated against identical peaks.
Run in the 'besra' environment, since it imports their module.
"""
import argparse
import sys
from pathlib import Path

import mne
import numpy as np

BESRA = Path.home() / "Projects/besra-sleep-eeg-fmri"
sys.path.insert(0, str(BESRA / "src" / "preprocessing"))
sys.path.insert(0, str(BESRA))
try:
    from src.preprocessing.mr_artifacts import r_peaks, r_peaks_mne
except ImportError:
    from mr_artifacts import r_peaks, r_peaks_mne

TMIN, TMAX = -0.185, 0.555  # same window as besra's heartbeat-locked figure


def locked_p2p(raw: mne.io.BaseRaw, peaks: np.ndarray, channel: str) -> tuple[float, int]:
    """Peak-to-peak of the heartbeat-locked average at one channel, in microvolts."""
    sf = raw.info["sfreq"]
    x = raw.get_data(picks=[channel])[0] * 1e6
    a, b = int(round(TMIN * sf)), int(round(TMAX * sf))
    segs = [x[p + a: p + b] for p in peaks if p + a >= 0 and p + b <= len(x)]
    avg = np.mean(segs, axis=0)
    return float(avg.max() - avg.min()), len(segs)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ours", type=Path, required=True)
    parser.add_argument("--theirs", type=Path, required=True)
    parser.add_argument("--channel", default="O1")
    args = parser.parse_args()

    ours = mne.io.read_raw_fif(args.ours, preload=True, verbose="error")
    theirs = mne.io.read_raw_fif(args.theirs, preload=True, verbose="error")
    for r in (ours, theirs):
        assert r.info["sfreq"] == 250.0, "both files must be 250 Hz"

    # Detect R-peaks once, on the ECG of besra's output, with both detectors
    ecg = theirs.get_data(picks=["ECG"])[0]
    detectors = {"besra_refined": np.asarray(r_peaks(ecg, 250.0), dtype=int),
                 "mne_default": np.asarray(r_peaks_mne(ecg, 250.0), dtype=int)}

    print(f"Channel {args.channel}, window {TMIN * 1000:.0f} to {TMAX * 1000:.0f} ms\n")
    for det_name, peaks in detectors.items():
        print(f"Detector: {det_name} ({len(peaks)} beats)")
        for label, raw in (("ours (gradient only)", ours), ("besra (gradient + BCG)", theirs)):
            p2p, n = locked_p2p(raw, peaks, args.channel)
            print(f"  {label:<24} peak-to-peak {p2p:6.1f} uV  ({n} beats used)")
        print()


if __name__ == "__main__":
    main()