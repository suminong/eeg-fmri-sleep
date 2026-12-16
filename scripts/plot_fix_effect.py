"""Figure: effect of removing inserted R-peaks on the BCG residual (80 runs).

Reads the both-parity evaluations with besra's peaks and with pruned peaks, plus the
detection screen, and saves reports/figures/bcg_fix_effect.png.
(a) paired residual, besra vs pruned, for clean and detection-error runs
(b) relative change vs fraction of implausibly short RR intervals
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from scipy.stats import spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
EVAL = ROOT / "reports/bcg_eval"
OUT = ROOT / "reports/figures/bcg_fix_effect.png"
SCOPE = "median_channels"  # or "O1"

ERR, CLEAN = "#C0392B", "#7F8C8D"
GROUPS = [(False, "Clean detection", CLEAN, "o", 0), (True, "Detection error", ERR, "s", 1)]


def load() -> pd.DataFrame:
    keep = ["run", "n_beats", "standard", "sham_standard_95"]
    frames = []
    for tag in ("besra", "pruned"):
        e = pd.read_csv(EVAL / f"all_{tag}_v2.csv")
        e = e[e.scope == SCOPE].copy()
        e["run"] = e.file.str.split("_eeg").str[0]
        frames.append(e[keep])
    sc = pd.read_csv(EVAL / "detection_screen.csv").rename(columns={"file": "run"})
    m = frames[0].merge(frames[1], on="run", suffixes=("_b", "_p")).merge(sc, on="run")
    m["rel_change"] = (m.standard_p - m.standard_b) / m.standard_b
    return m


def main() -> None:
    m = load()
    rho = spearmanr(m.frac_short, m.rel_change)
    for lab, g in m.groupby("detection_error"):
        p = wilcoxon(g.standard_p, g.standard_b).pvalue
        print(f"error={lab}: n={len(g)}, median {g.standard_b.median():.2f} -> {g.standard_p.median():.2f} uV, "
              f"median rel change {100 * g.rel_change.median():+.1f}%, Wilcoxon p={p:.2g}")
    print(f"Spearman frac_short vs rel change: rho={rho.statistic:.2f}, p={rho.pvalue:.2g}, n={len(m)}")

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.38})

    # (a) paired residual
    for lab, name, col, mk, k in GROUPS:
        g = m[m.detection_error == lab]
        x0, x1 = k * 2.2, k * 2.2 + 1
        for _, row in g.iterrows():
            a.plot([x0, x1], [row.standard_b, row.standard_p], color=col, lw=0.5, alpha=0.35)
        a.scatter(np.full(len(g), x0), g.standard_b, s=8, color=col, alpha=0.5, marker=mk, lw=0)
        a.scatter(np.full(len(g), x1), g.standard_p, s=8, color=col, alpha=0.5, marker=mk, lw=0)
        a.plot([x0, x1], [g.standard_b.median(), g.standard_p.median()], color=col, lw=2.2, marker=mk,
               ms=6, mec="black", mew=0.6, zorder=5)
        p = wilcoxon(g.standard_p, g.standard_b).pvalue
        ptxt = "p < 0.001" if p < 0.001 else f"p = {p:.2f}"
        a.text((x0 + x1) / 2, 34, f"{name}\nn = {len(g)}, {ptxt}", ha="center", va="bottom", fontsize=8)
    a.set_yscale("log")
    a.yaxis.set_major_locator(FixedLocator([2, 5, 10, 20]))
    a.yaxis.set_minor_locator(NullLocator())
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_ylim(1.0, 60)
    a.set_xticks([0, 1, 2.2, 3.2])
    a.set_xticklabels(["besra", "pruned", "besra", "pruned"])
    a.set_xlim(-0.5, 3.7)
    a.set_ylabel("BCG residual (µV, channel median)")
    a.set_title("Fix lowers residual only in error runs")
    a.text(0.98, 0.03, "↓ lower = better", transform=a.transAxes, ha="right", va="bottom",
           fontsize=8, color="#6B6B6B")

    # (b) dose response
    for lab, name, col, mk, _ in GROUPS:
        g = m[m.detection_error == lab]
        b.scatter(100 * g.frac_short, 100 * g.rel_change, s=16, color=col, marker=mk, alpha=0.75, lw=0, label=name)
    b.axhline(0, color="#6B6B6B", lw=0.7, zorder=0)
    b.axvline(5, color="#6B6B6B", lw=0.7, ls=(0, (3, 3)), zorder=0)
    b.text(5.5, 52, "error threshold", fontsize=7, color="#6B6B6B", va="top")
    b.set_xlabel("Implausibly short RR intervals (%)")
    b.set_ylabel("Change in residual after fix (%)")
    b.set_title(f"More inserted beats, larger drop (ρ = {rho.statistic:.2f})")
    b.legend(loc="upper right", handletextpad=0.3)
    b.margins(0.04)

    for ax, letter in ((a, "a"), (b, "b")):
        ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=400, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()