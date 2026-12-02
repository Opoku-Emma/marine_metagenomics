"""What the fungal calls rest on: supported vs weak per phylum, the 06 cautions behind weak calls (UpSet) and
best-hit identity."""

from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from mfg.figures.summary.common import (
    GRID_COLOR,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    SUPPORTED_COLOR,
    WEAK_COLOR,
    WEAK_EDGE,
    Inputs,
    header,
    save,
    tidy,
)

## === START: Labels === ##
ALL_CALLS_COLOR = INK_SECONDARY
NEUTRAL_BAR = "#8f8d86"
# 06's caution text (before its parenthesis) -> short label.
CAUTIONS = {
    "contig mostly non-fungal": "Contig mostly non-fungal",
    "call rests on a single database hit": "Call rests on one database hit",
    "short protein": "Short protein (< 100 aa)",
    "MetaEuk's reference protein is not fungal": "MetaEuk's reference not fungal",
    "most database hits are not fungal": "Most hits non-fungal (2nd search)",
    "weak MetaEuk hit": "Weak MetaEuk hit",
}
UPSET_COMBINATIONS = 15
## === END: Labels === ##


## === START: Phyla === ##
def plot_phyla(inputs: Inputs, out_dir: Path):
    """Calls and supported calls per fungal phylum (log scale), and the supported share."""
    leaves = pd.read_csv(inputs.fungal_leaves, sep="\t")
    phyla = (leaves.groupby("lineage").agg(calls=("proteins", "sum"), supported=("supported", "sum"))
             .sort_values("calls").reset_index())
    phyla["pct_supported"] = 100 * phyla.supported / phyla.calls
    phyla.sort_values("calls", ascending=False).to_csv(out_dir / "fungal_phyla.tsv", sep="\t", index=False)
    y = np.arange(len(phyla))

    fig, (ax, ax_pct) = plt.subplots(1, 2, figsize=(11, 6.6), sharey=True, facecolor="white",
                                     gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.08,
                                                  "left": 0.2, "right": 0.97, "top": 0.86, "bottom": 0.1})
    shown = phyla.supported > 0
    ax.hlines(y[shown], phyla.supported[shown], phyla.calls[shown], color=GRID_COLOR, linewidth=2.2, zorder=1)
    ax.scatter(phyla.calls, y, s=46, color=ALL_CALLS_COLOR, zorder=3, label="all fungal calls")
    ax.scatter(phyla.supported[shown], y[shown], s=46, color=SUPPORTED_COLOR, edgecolor="white", linewidth=1.2,
               zorder=3, label="supported calls")
    for yi in y[~shown]:
        ax.text(1.05, yi, "0 supported", va="center", fontsize=7.5, color=INK_MUTED)
    ax.set_xscale("log")
    ax.set_xlim(0.9, phyla.calls.max() * 1.6)
    ax.set_yticks(y, phyla.lineage)
    ax.set_xlabel("proteins called fungal (log scale)", fontsize=9, color=INK_SECONDARY)
    tidy(ax)
    ax.legend(loc="lower right", frameon=False, fontsize=8.5, labelcolor=INK_SECONDARY)

    ax_pct.barh(y, phyla.pct_supported, height=0.6, color=SUPPORTED_COLOR, linewidth=0)
    for yi, value, n in zip(y, phyla.pct_supported, phyla.supported):
        ax_pct.text(value + 0.3, yi, f"{value:.1f}%  ({n:,})", va="center", fontsize=7.5, color=INK_SECONDARY)
    ax_pct.set_xlim(0, max(phyla.pct_supported.max() * 1.45, 5))
    ax_pct.set_xlabel("% of the phylum's calls supported", fontsize=9, color=INK_SECONDARY)
    tidy(ax_pct)
    ax_pct.tick_params(axis="y", length=0)

    total, supported = int(phyla.calls.sum()), int(phyla.supported.sum())
    header(fig, "Few fungal calls pass review in any phylum",
           f"{total:,} fungal calls, {supported:,} supported ({100 * supported / total:.1f}%); phylum from the NCBI "
           "lineage of each call (fungal tree).")
    save(fig, out_dir, "fungal_phyla_supported")
## === END: Phyla === ##


## === START: Cautions === ##
def caution_sets(evidence: pd.DataFrame) -> pd.Series:
    """Each weak call's cautions as a frozenset of short labels."""
    def parse(text):
        names = {c.strip().split(" (")[0] for c in str(text).split(";") if c.strip()}
        return frozenset(CAUTIONS[n] for n in names)
    weak = evidence[evidence.verdict == "weak"]
    return weak.cautions.fillna("").map(parse)


def plot_cautions(inputs: Inputs, out_dir: Path):
    """UpSet plot: caution totals (left), the most common combinations (bars) and their members (matrix)."""
    evidence = pd.read_csv(inputs.evidence, sep="\t", usecols=["verdict", "cautions"])
    sets = caution_sets(evidence)
    combos = Counter(sets).most_common()
    pd.DataFrame([{"cautions": "; ".join(sorted(c)), "n_cautions": len(c), "weak_calls": n} for c, n in combos]) \
        .to_csv(out_dir / "caution_combinations.tsv", sep="\t", index=False)
    totals = Counter(c for s in sets for c in s)
    order = [c for c, _ in totals.most_common()]
    top = combos[:UPSET_COMBINATIONS]
    rest = sum(n for _, n in combos[UPSET_COMBINATIONS:])

    fig = plt.figure(figsize=(12, 7.2), facecolor="white")
    ax_bars = fig.add_axes([0.45, 0.42, 0.53, 0.43])
    ax_matrix = fig.add_axes([0.45, 0.08, 0.53, 0.32], sharex=ax_bars)
    ax_sets = fig.add_axes([0.26, 0.08, 0.17, 0.32], sharey=ax_matrix)
    x = np.arange(len(top))
    rows = {c: i for i, c in enumerate(reversed(order))}

    ax_bars.bar(x, [n for _, n in top], width=0.62, color=NEUTRAL_BAR, linewidth=0)
    ax_bars.set_xlim(-0.6, len(top) - 0.4)
    for xi, (_, n) in zip(x, top):
        ax_bars.text(xi, n, f"{n:,}", ha="center", va="bottom", fontsize=7.5, color=INK_SECONDARY)
    ax_bars.set_ylabel("weak calls with exactly\nthis combination", fontsize=8.5, color=INK_SECONDARY)
    tidy(ax_bars, grid_axis="y")
    ax_bars.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_bars.spines["bottom"].set_visible(False)

    for i in rows.values():
        if i % 2 == 0:
            ax_matrix.axhspan(i - 0.5, i + 0.5, color="#f6f5f1", zorder=0, linewidth=0)
    for xi, (combo, _) in zip(x, top):
        ys = sorted(rows[c] for c in combo)
        ax_matrix.scatter([xi] * len(rows), list(rows.values()), s=34, color="#e3e1db", zorder=1)
        ax_matrix.scatter([xi] * len(ys), ys, s=40, color=INK_PRIMARY, zorder=3)
        if len(ys) > 1:
            ax_matrix.vlines(xi, ys[0], ys[-1], color=INK_PRIMARY, linewidth=1.6, zorder=2)
    ax_matrix.set_ylim(-0.5, len(rows) - 0.5)
    ax_matrix.axis("off")

    ax_sets.barh(list(rows.values()), [totals[c] for c in rows], height=0.55, color=NEUTRAL_BAR, linewidth=0)
    for c, i in rows.items():
        ax_sets.text(totals[c], i, f"{totals[c]:,} ", ha="right", va="center", fontsize=7.5, color=INK_SECONDARY)
        ax_sets.text(-0.02, i, c, transform=ax_sets.get_yaxis_transform(), ha="right", va="center",
                     fontsize=8.5, color=INK_PRIMARY)
    ax_sets.set_xlim(max(totals.values()) * 1.45, 0)
    ax_sets.set_xlabel("weak calls with the caution", fontsize=8.5, color=INK_SECONDARY)
    tidy(ax_sets)
    ax_sets.tick_params(axis="y", left=False, labelleft=False)
    ax_sets.tick_params(axis="x", labelsize=7.5)
    ax_sets.spines["left"].set_visible(False)

    single = sum(n for c, n in combos if len(c) == 1)
    header(fig, "Why fungal calls are weak",
           f"{len(sets):,} weak calls (at least one caution); {single:,} have exactly one. Top {len(top)} of "
           f"{len(combos)} combinations shown; {rest:,} calls fall in the rest.")
    save(fig, out_dir, "fungal_caution_upset")
## === END: Cautions === ##


## === START: Identity === ##
def plot_identity(inputs: Inputs, out_dir: Path):
    """Best realigned hit identity of supported and weak fungal calls, one panel each."""
    evidence = pd.read_csv(inputs.evidence, sep="\t", usecols=["verdict", "best_hit_identity"])
    evidence["best_hit_identity"] = pd.to_numeric(evidence.best_hit_identity, errors="coerce")
    bins = np.arange(0.2, 1.0001, 0.025)
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.6), sharex=True, facecolor="white",
                             gridspec_kw={"hspace": 0.32, "left": 0.09, "right": 0.97, "top": 0.82, "bottom": 0.09})
    styles = {"supported": dict(color=SUPPORTED_COLOR, edgecolor="white"),
              "weak": dict(color=WEAK_COLOR, edgecolor=WEAK_EDGE)}
    for ax, verdict in zip(axes, ("supported", "weak")):
        values = evidence.loc[evidence.verdict == verdict, "best_hit_identity"].dropna()
        ax.hist(values.clip(lower=bins[0]), bins=bins, linewidth=0.5, **styles[verdict])
        ax.axvline(0.5, color=INK_SECONDARY, linewidth=0.9, linestyle=(0, (3, 3)))
        ax.axvline(values.median(), color=INK_PRIMARY, linewidth=1.4)
        ax.text(values.median() + 0.006, 0.97, f"median {values.median():.2f}", transform=ax.get_xaxis_transform(),
                fontsize=8, color=INK_PRIMARY, va="top")
        ax.set_title(f"{verdict.capitalize()} calls: {len(values):,}; {100 * (values < 0.5).mean():.0f}% below 50% identity",
                     loc="left", fontsize=10, fontweight="bold", color=INK_PRIMARY)
        ax.set_ylabel("fungal calls", fontsize=9, color=INK_SECONDARY)
        tidy(ax, grid_axis="y")
    axes[1].set_xlabel("amino-acid identity to the best UniProtKB hit (realigned); values below 0.2 in the "
                       "first bin", fontsize=9, color=INK_SECONDARY)
    axes[1].xaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    all_values = evidence.best_hit_identity.dropna()
    header(fig, "Most fungal calls are distant from any reference protein",
           f"{100 * (all_values < 0.5).mean():.0f}% of {len(all_values):,} fungal calls are under 50% identity to "
           "their best hit: novel lineages, or proteins misassigned to fungi.")
    save(fig, out_dir, "fungal_identity_histogram")
## === END: Identity === ##


def plot(inputs: Inputs, out_dir: Path):
    """The phylum, cautions and identity figures."""
    plot_phyla(inputs, out_dir)
    plot_cautions(inputs, out_dir)
    plot_identity(inputs, out_dir)
