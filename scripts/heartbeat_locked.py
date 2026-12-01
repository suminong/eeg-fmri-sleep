"""Heartbeat-locked average at one channel, to compare pulse artifact size across pipelines."""
import argparse
from pathlib import Path

import mne
import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("fif", type=Path)
    parser.add_argument("--channel", default="O1")
    parser.add_argument("--tmin", type=float, default=-0.185)  # same window as the besra figure
    parser.add_argument("--tmax", type=float, default=0.555)
    args = parser.parse_args()

    raw = mne.io.read_raw_fif(args.fif, preload=True, verbose="error")
    if "ECG" in raw.ch_names:
        raw.set_channel_types({"ECG": "ecg"})

    # R-peaks from the ECG channel; detection may differ slightly from besra's refined detector
    events, _, _ = mne.preprocessing.find_ecg_events(raw, ch_name="ECG", verbose="error")
    epochs = mne.Epochs(raw, events, tmin=args.tmin, tmax=args.tmax, picks=[args.channel],
                        baseline=None, preload=True, verbose="error")
    avg = epochs.get_data()[:, 0, :].mean(axis=0) * 1e6  # volts to microvolts
    hr = 60 / np.median(np.diff(events[:, 0]) / raw.info["sfreq"])

    print(f"{args.fif.name}: {len(events)} beats, ~{hr:.0f} bpm, "
          f"{args.channel} heartbeat-locked peak-to-peak {avg.max() - avg.min():.1f} uV")


if __name__ == "__main__":
    main()