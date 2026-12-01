"""Feasibility check for the hemispheric-asymmetry question, using staging only.

Per run: sleep-onset latency (first non-wake epoch, and first N2), and N2 epoch counts.
Per subject: whether the first and last sleep runs both have enough N2 to compare.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from count_stages import load_staging  # noqa: E402

EPOCH_MIN = 0.5  # one 30-s epoch in minutes


def run_table(df: pd.DataFrame) -> pd.DataFrame:
    """One row per run: onset latencies and N2 counts (confident labels only)."""
    rows = []
    for (sub, sess, task), g in df.groupby(["subject", "session", "task"]):
        g = g.sort_values("epoch_start_sec")
        stage = g["stage"].to_numpy()
        conf = np.isin(stage, ["W", "N1", "N2", "N3"])

        sleep_idx = np.flatnonzero(np.isin(stage, ["N1", "N2", "N3"]))
        n2_idx = np.flatnonzero(np.isin(stage, ["N2", "N3"]))
        rows.append({
            "subject": sub,
            "session": sess,
            "task": task,
            "run": int(sess.split("run-")[1]),
            "n_epochs": len(g),
            "n_confident": int(conf.sum()),
            "n_wake": int((stage == "W").sum()),
            "n_n2": int(np.isin(stage, ["N2", "N3"]).sum()),
            # Latency in minutes from run start; NaN if the person never fell asleep in this run
            "onset_any_sleep_min": sleep_idx[0] * EPOCH_MIN if len(sleep_idx) else np.nan,
            "onset_n2_min": n2_idx[0] * EPOCH_MIN if len(n2_idx) else np.nan,
        })
    return pd.DataFrame(rows).sort_values(["subject", "task", "run"])


def subject_table(runs: pd.DataFrame, min_n2: int) -> pd.DataFrame:
    """Per subject: first vs last sleep run, and whether both have at least `min_n2` N2 epochs."""
    rows = []
    for sub, g in runs[runs.task == "sleep"].groupby("subject"):
        g = g.sort_values("run")
        first, last = g.iloc[0], g.iloc[-1]
        rows.append({
            "subject": sub,
            "n_sleep_runs": len(g),
            "first_run": int(first.run),
            "last_run": int(last.run),
            "n2_first": int(first.n_n2),
            "n2_last": int(last.n_n2),
            "onset_first_min": first.onset_any_sleep_min,
            "onset_last_min": last.onset_any_sleep_min,
            "runs_with_enough_n2": int((g.n_n2 >= min_n2).sum()),
            "eligible_first_vs_last": bool(len(g) >= 2 and first.n_n2 >= min_n2 and last.n_n2 >= min_n2),
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--src", type=Path, default=Path.home() / "Desktop/OpenNeuro/sourcedata")
    parser.add_argument("--min-n2", type=int, default=6, help="N2 epochs needed per run (6 = 3 min)")
    parser.add_argument("--out", type=Path, default=Path("reports/asymmetry"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    df = load_staging(args.src)
    runs = run_table(df)
    subs = subject_table(runs, args.min_n2)
    runs.to_csv(args.out / "runs.csv", index=False)
    subs.to_csv(args.out / "subjects.csv", index=False)

    sleep = runs[runs.task == "sleep"]
    print("\nSleep runs")
    print(f"  runs: {len(sleep)}, with any sleep: {sleep.onset_any_sleep_min.notna().sum()}, "
          f"with N2: {sleep.onset_n2_min.notna().sum()}")
    print(f"  median onset (any sleep): {sleep.onset_any_sleep_min.median():.1f} min, "
          f"(N2): {sleep.onset_n2_min.median():.1f} min")
    print(f"  runs with >= {args.min_n2} N2 epochs: {(sleep.n_n2 >= args.min_n2).sum()}")

    print("\nOnset latency by sleep-run number (median minutes, runs that fell asleep)")
    print(sleep.groupby("run").agg(n_runs=("subject", "size"),
                                   onset_any=("onset_any_sleep_min", "median"),
                                   onset_n2=("onset_n2_min", "median"),
                                   median_n2=("n_n2", "median")).round(1).to_string())

    n_elig = int(subs.eligible_first_vs_last.sum())
    print(f"\nSubjects eligible for first vs last sleep run (>= {args.min_n2} N2 each): {n_elig} / {len(subs)}")
    for k in (3, 6, 10):
        n = int(((subs.n2_first >= k) & (subs.n2_last >= k) & (subs.n_sleep_runs >= 2)).sum())
        print(f"  threshold {k:>2} N2 epochs ({k * EPOCH_MIN:.1f} min): {n} subjects")

    print("\n" + subs.to_string(index=False))
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()