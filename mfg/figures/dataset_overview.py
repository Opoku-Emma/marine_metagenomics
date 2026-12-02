"""Dataset overview (D54, ported from v1's 03c): an eight-panel figure of run metadata and assembly statistics, the same
runs per basin and per year as a two-panel figure, and their tables, from data/sample_metadata.csv and 01's inventory.

Usage: python -m mfg.figures.dataset_overview [--included] (figures/dataset_overview.sh)
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.ticker import MaxNLocator

from mfg.common.paths import MANIFEST, RESULTS, SAMPLE_METADATA, stage_dir
from mfg.common.plotting import (
    BASIN_COLORS,
    GRID_COLOR,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    SINGLE_SERIES_COLOR,
    plt,
    save,
    tidy,
)
from mfg.common.regions import BASINS, assign_region, basin
from mfg.common.settings import load

## === START: Classes === ##
OUT_DIR = RESULTS / "dataset_overview"
# --included: the same figures and tables for the runs the pipeline analyses (D61).
INCLUDED_DIR = OUT_DIR / "included_runs"
DEPTH_CLASSES = (("0–5 m", 0, 5), ("5–20 m", 5, 20), ("20–100 m", 20, 100), ("100–500 m", 100, 500),
                 ("500–2,000 m", 500, 2000), ("> 2,000 m", 2000, np.inf))
DEPTH_OTHER, NOT_REPORTED = "other text", "not reported"
YEAR_MISSING = "no date"
NO_COORDINATES = "no coordinates"
DEPTH_NUMBER = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(?:m|meters?)?\s*$", re.IGNORECASE)
DEPTH_RANGE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(?:m)?\s*-\s*(\d+(?:\.\d+)?)\s*(?:m|m below surface)?\s*$", re.IGNORECASE)
YEAR = re.compile(r"^(\d{4})")
COUNT_VARIABLES = ("basin", "region", "collection_year", "depth_class", "instrument_model",
                   "library_strategy", "library_source", "library_layout")
## === END: Classes === ##


## === START: Parsing === ##
def depth_metres(text) -> float:
    """Depth in metres from ENA's free text: a number with optional unit, 'surface', or a range (its midpoint); else NaN."""
    if pd.isna(text):
        return np.nan
    text = str(text).strip()
    if text.lower() == "surface":
        return 0.0
    if m := DEPTH_NUMBER.match(text):
        return float(m.group(1))
    if m := DEPTH_RANGE.match(text):
        return (float(m.group(1)) + float(m.group(2))) / 2
    return np.nan


def depth_class(text, metres: float) -> str:
    """Depth class of a run: one of DEPTH_CLASSES, or "other text" / "not reported"."""
    if pd.isna(text) or str(text).strip() == "":
        return NOT_REPORTED
    if np.isnan(metres):
        return DEPTH_OTHER
    for label, lo, hi in DEPTH_CLASSES:
        if lo <= metres < hi:
            return label
    return DEPTH_CLASSES[-1][0]


def collection_year(text) -> str:
    """Four-digit year at the start of ENA's collection date, or "no date"."""
    m = YEAR.match(str(text)) if pd.notna(text) else None
    return m.group(1) if m else YEAR_MISSING


def inventory_table(run_ids) -> pd.DataFrame:
    """Assembly size and contig count per run from 01's inventory; runs without one (unusable inputs) are absent."""
    rows = []
    for run in run_ids:
        path = stage_dir("inventory") / run / "inventory.tsv"
        if path.is_file():
            row = pd.read_csv(path, sep="\t", usecols=["contig_count", "total_bp"]).iloc[0]
            rows.append({"run_accession": run, "assembly_bp": row["total_bp"], "contigs": row["contig_count"]})
    return pd.DataFrame(rows, columns=["run_accession", "assembly_bp", "contigs"])


def load_runs() -> pd.DataFrame:
    """One row per run: ENA metadata with parsed basin, year and depth, joined to 01's assembly size and contigs."""
    runs = pd.read_csv(SAMPLE_METADATA)
    runs = runs.merge(inventory_table(runs.run_accession), on="run_accession", how="left", validate="one_to_one")
    located = runs.lat.notna() & runs.lon.notna()
    runs["region"] = [assign_region(la, lo) if ok else NO_COORDINATES for la, lo, ok in zip(runs.lat, runs.lon, located)]
    runs["basin"] = [basin(la, lo) if ok else NO_COORDINATES for la, lo, ok in zip(runs.lat, runs.lon, located)]
    runs["collection_year"] = runs.collection_date.map(collection_year)
    runs["depth_m"] = runs.depth.map(depth_metres)
    runs["depth_class"] = [depth_class(t, d) for t, d in zip(runs.depth, runs.depth_m)]
    runs["base_gbp"] = runs.base_count / 1e9
    runs["assembly_mbp"] = runs.assembly_bp / 1e6
    return runs


def included_runs(runs: pd.DataFrame, manifest: Path) -> pd.DataFrame:
    """Only the runs listed in MANIFEST (a run ID per line, or a path whose last part is the run ID)."""
    ids = {Path(line).name for line in manifest.read_text().splitlines() if line.strip()}
    missing = ids - set(runs.run_accession)
    if missing:
        raise SystemExit(f"ERROR: {len(missing)} runs in {manifest} have no row in {SAMPLE_METADATA}.")
    return runs[runs.run_accession.isin(ids)].reset_index(drop=True)


def split_early(runs: pd.DataFrame, first_year: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Runs collected before first_year, and the rest (undated runs stay with the rest)."""
    dated = runs.collection_year != YEAR_MISSING
    early = dated & (pd.to_numeric(runs.collection_year, errors="coerce") < first_year)
    return runs[early], runs[~early]
## === END: Parsing === ##


## === START: Tables === ##
def basin_table(runs: pd.DataFrame) -> pd.DataFrame:
    """Per basin: runs, sites, biosamples, collection years, median sequencing output, assembly size, contigs, depth."""
    dated = runs[runs.collection_year != YEAR_MISSING]
    sites = runs.dropna(subset=["lat", "lon"]).drop_duplicates(["lat", "lon"]).basin.value_counts()
    table = runs.groupby("basin").agg(
        runs=("run_accession", "size"),
        biosamples=("sample_accession", "nunique"),
        median_base_gbp=("base_gbp", "median"),
        median_assembly_mbp=("assembly_mbp", "median"),
        median_contigs=("contigs", "median"),
        runs_with_depth=("depth_m", "count"),
        median_depth_m=("depth_m", "median"),
    )
    years = dated.groupby("basin").collection_year.agg(first_year="min", last_year="max")
    table = table.join(years).reset_index()
    table.insert(2, "sites", table.basin.map(sites).fillna(0).astype(int))
    order = [*BASINS, NO_COORDINATES]
    table["order"] = table.basin.map(order.index)
    return table.sort_values("order").drop(columns="order")


def count_table(runs: pd.DataFrame) -> pd.DataFrame:
    """Long table of runs per value for every categorical variable."""
    parts = []
    for variable in COUNT_VARIABLES:
        counts = runs[variable].fillna(NOT_REPORTED).value_counts()
        parts.append(pd.DataFrame({"variable": variable, "value": counts.index, "runs": counts.values,
                                   "share": counts.values / len(runs)}))
    return pd.concat(parts, ignore_index=True)


def headline_numbers(runs: pd.DataFrame) -> pd.DataFrame:
    """(measure, value) rows: runs, sites, biosamples, collection dates, depth, sequencing output and assembly size."""
    sites = runs.dropna(subset=["lat", "lon"])[["lat", "lon"]].drop_duplicates().shape[0]
    dated = runs[runs.collection_year != YEAR_MISSING].collection_year
    rows = [
        ("runs", len(runs)), ("sampling_sites", sites), ("biosamples", runs.sample_accession.nunique()),
        ("runs_dated", len(dated)), ("first_collection_year", dated.min()), ("last_collection_year", dated.max()),
        ("runs_without_usable_date", int((runs.collection_year == YEAR_MISSING).sum())),
        ("runs_with_parsable_depth", int(runs.depth_m.notna().sum())),
        ("median_depth_m", round(runs.depth_m.median(), 1)),
        ("runs_depth_other_text", int((runs.depth_class == DEPTH_OTHER).sum())),
        ("runs_depth_not_reported", int((runs.depth_class == NOT_REPORTED).sum())),
        ("median_base_gbp", round(runs.base_gbp.median(), 3)),
        ("min_base_gbp", round(runs.base_gbp.min(), 3)), ("max_base_gbp", round(runs.base_gbp.max(), 3)),
        ("median_assembly_mbp", round(runs.assembly_mbp.median(), 1)),
        ("median_contigs", round(runs.contigs.median(), 0)),
        ("runs_in_inventory", int(runs.assembly_bp.notna().sum())),
    ]
    return pd.DataFrame(rows, columns=["measure", "value"])
## === END: Tables === ##


## === START: Panels === ##
def labels(ax, xlabel="", ylabel="", grid_axis="") -> None:
    """The shared axis tidying plus this figure's axis labels."""
    tidy(ax, grid_axis=grid_axis)
    ax.tick_params(labelsize=8, length=2)
    ax.set_xlabel(xlabel, fontsize=8.5, color=INK_SECONDARY)
    ax.set_ylabel(ylabel, fontsize=8.5, color=INK_SECONDARY)


def title(ax, letter, text) -> None:
    """Bold left-aligned panel title with its letter."""
    ax.set_title(f"{letter}  {text}", loc="left", fontsize=10, fontweight="bold", color=INK_PRIMARY, pad=8)


def panel_basins(ax, runs: pd.DataFrame) -> None:
    """Runs per basin, each bar labelled with its runs and sites."""
    counts = runs.basin.value_counts()
    names = [b for b in BASINS if b in counts.index]
    sites = {b: runs[runs.basin == b][["lat", "lon"]].drop_duplicates().shape[0] for b in names}
    y = np.arange(len(names))[::-1]
    ax.barh(y, [counts[b] for b in names], color=[BASIN_COLORS[b] for b in names], height=0.7, linewidth=0)
    for yi, b in zip(y, names):
        ax.text(counts[b] + counts.max() * 0.015, yi, f"{counts[b]:,} runs · {sites[b]:,} sites",
                va="center", fontsize=8, color=INK_SECONDARY)
    ax.set_yticks(y, names)
    ax.set_xlim(0, counts.max() * 1.45)
    labels(ax, xlabel="runs")


def panel_years(ax, runs: pd.DataFrame, early: pd.DataFrame | None = None, first_year: int = 0) -> None:
    """Runs per collection year stacked by basin, noting undated runs and any early runs left out."""
    dated = runs[runs.collection_year != YEAR_MISSING]
    years = np.arange(int(dated.collection_year.min()), int(dated.collection_year.max()) + 1)
    bottom = np.zeros(len(years))
    for name in BASINS:
        counts = dated[dated.basin == name].collection_year.astype(int).value_counts().reindex(years, fill_value=0).values
        ax.bar(years, counts, bottom=bottom, color=BASIN_COLORS[name], width=0.8, linewidth=0, label=name)
        bottom += counts
    ax.set_xlim(years[0] - 0.6, years[-1] + 0.6)
    ax.xaxis.set_major_locator(MaxNLocator(8, integer=True))
    labels(ax, xlabel="collection year", ylabel="runs")
    note = f"{(runs.collection_year == YEAR_MISSING).sum():,} runs without a usable date"
    if early is not None and len(early):
        found = sorted(early.collection_year.unique())
        when = f"from {found[0]}" if len(found) == 1 else f"from before {first_year}"
        note += f"\n{len(early):,} run{'s' if len(early) > 1 else ''} {when} not shown"
    ax.text(0.02, 0.95, note, transform=ax.transAxes, va="top", fontsize=8, color=INK_MUTED)
    # A two-line note pushes the legend down (the tall 2013 bar leaves no room to the right).
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_SECONDARY, loc="upper left",
              bbox_to_anchor=(0.0, 0.84 if "\n" in note else 0.9), handlelength=1, handleheight=1)


def panel_depth(ax, runs: pd.DataFrame) -> None:
    """Runs per reported depth class, with the median of the parsable depths."""
    names = [c[0] for c in DEPTH_CLASSES] + [DEPTH_OTHER, NOT_REPORTED]
    counts = runs.depth_class.value_counts().reindex(names, fill_value=0)
    y = np.arange(len(names))[::-1]
    colors = [SINGLE_SERIES_COLOR] * len(DEPTH_CLASSES) + [INK_MUTED, GRID_COLOR]
    ax.barh(y, counts.values, color=colors, height=0.7, linewidth=0)
    for yi, n in zip(y, counts.values):
        ax.text(n + counts.max() * 0.015, yi, f"{n:,}", va="center", fontsize=8, color=INK_SECONDARY)
    ax.set_yticks(y, names)
    ax.set_xlim(0, counts.max() * 1.2)
    labels(ax, xlabel="runs")
    parsed = runs.depth_m.dropna()
    ax.text(0.98, 0.95, f"{len(parsed):,} runs with a depth in metres\nmedian {parsed.median():.0f} m",
            transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK_MUTED)


def panel_instruments(ax, runs: pd.DataFrame) -> None:
    """Runs per sequencing instrument."""
    counts = runs.instrument_model.value_counts()
    y = np.arange(len(counts))[::-1]
    ax.barh(y, counts.values, color=SINGLE_SERIES_COLOR, height=0.7, linewidth=0)
    for yi, n in zip(y, counts.values):
        ax.text(n + counts.max() * 0.015, yi, f"{n:,}", va="center", fontsize=8, color=INK_SECONDARY)
    ax.set_yticks(y, counts.index)
    ax.set_xlim(0, counts.max() * 1.2)
    labels(ax, xlabel="runs")


def log_hist(ax, values: pd.Series, xlabel: str, unit: str, decimals=1) -> None:
    """Histogram on log-spaced bins with the median marked."""
    values = values.dropna()
    values = values[values > 0]
    bins = np.logspace(np.log10(values.min()), np.log10(values.max()), 41)
    ax.hist(values, bins=bins, color=SINGLE_SERIES_COLOR, linewidth=0)
    ax.set_xscale("log")
    median = values.median()
    ax.axvline(median, color=INK_PRIMARY, linewidth=0.8)
    ax.text(median * 1.15, ax.get_ylim()[1] * 0.95, f"median {median:,.{decimals}f} {unit}", va="top",
            fontsize=8, color=INK_PRIMARY)
    labels(ax, xlabel=xlabel, ylabel="runs", grid_axis="y")
    ax.text(0.02, 0.95, f"n = {len(values):,}", transform=ax.transAxes, va="top", fontsize=8, color=INK_MUTED)


def panel_scatter(ax, runs: pd.DataFrame) -> None:
    """Assembly size against sequencing output per run, with Spearman's rho."""
    both = runs.dropna(subset=["base_gbp", "assembly_mbp"])
    both = both[(both.base_gbp > 0) & (both.assembly_mbp > 0)]
    ax.scatter(both.base_gbp, both.assembly_mbp, s=6, color=to_rgba(INK_MUTED, 0.35), linewidths=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    labels(ax, xlabel="sequencing output per run (Gbp)", ylabel="assembly size (Mbp)", grid_axis="both")
    rho = both[["base_gbp", "assembly_mbp"]].corr(method="spearman").iloc[0, 1]
    ax.text(0.02, 0.95, f"Spearman ρ = {rho:.2f}, n = {len(both):,}", transform=ax.transAxes, va="top",
            fontsize=8, color=INK_MUTED)


def strategy_tile(runs: pd.DataFrame) -> tuple[str, str]:
    """WGS share and a label counting the runs of every other library strategy, largest first."""
    counts = runs.library_strategy.value_counts()
    share = 100 * counts.get("WGS", 0) / len(runs)
    # One decimal when rounding would show 100% with other strategies still present.
    value = f"{share:.1f}%" if 99.5 <= share < 100 else f"{share:.0f}%"
    rest = ", ".join(f"{n:,} {s}" for s, n in counts.items() if s != "WGS")
    return value, "shotgun (WGS)" + (f"; {rest}" if rest else "")


def stat_tiles(fig, runs: pd.DataFrame) -> None:
    """A row of headline numbers above the panels."""
    sites = runs.dropna(subset=["lat", "lon"])[["lat", "lon"]].drop_duplicates().shape[0]
    dated = runs[runs.collection_year != YEAR_MISSING].collection_year
    tiles = [
        (f"{len(runs):,}", "runs (one assembly each)"),
        (f"{sites:,}", "sampling sites"),
        (f"{runs.sample_accession.nunique():,}", "ENA biosamples"),
        (f"{dated.min()}–{dated.max()}", f"collection years ({100 * len(dated) / len(runs):.0f}% dated)"),
        (f"{100 * (runs.library_layout == 'PAIRED').mean():.0f}%", "paired-end Illumina"),
        # Computed, not fixed text: the included runs drop the fosmid (CLONE) libraries.
        strategy_tile(runs),
    ]
    for i, (value, label) in enumerate(tiles):
        x = 0.04 + i * 0.158
        fig.text(x, 0.945, value, fontsize=17, fontweight="bold", color=INK_PRIMARY)
        fig.text(x, 0.925, label, fontsize=8, color=INK_SECONDARY)
## === END: Panels === ##


## === START: Figures === ##
def overview_figure(runs: pd.DataFrame, out_dir: Path) -> None:
    """dataset_overview: headline numbers and eight panels (a-h), as the supplement's caption describes them."""
    fig = plt.figure(figsize=(13, 14))
    grid = fig.add_gridspec(4, 2, left=0.08, right=0.97, top=0.88, bottom=0.05, hspace=0.5, wspace=0.35)
    axes = [fig.add_subplot(grid[r, c]) for r in range(4) for c in range(2)]
    stat_tiles(fig, runs)
    panel_basins(axes[0], runs)
    title(axes[0], "a", "Runs per ocean basin")
    panel_years(axes[1], runs)
    title(axes[1], "b", "Runs per collection year, by basin")
    panel_depth(axes[2], runs)
    title(axes[2], "c", "Sampling depth")
    panel_instruments(axes[3], runs)
    title(axes[3], "d", "Sequencing instrument")
    log_hist(axes[4], runs.base_gbp, "sequencing output per run (Gbp)", "Gbp")
    title(axes[4], "e", "Sequencing output per run")
    log_hist(axes[5], runs.assembly_mbp, "assembly size (Mbp)", "Mbp")
    title(axes[5], "f", "Assembly size")
    log_hist(axes[6], runs.contigs, "contigs per assembly", "contigs", decimals=0)
    title(axes[6], "g", "Contigs per assembly")
    panel_scatter(axes[7], runs)
    title(axes[7], "h", "Assembly size against sequencing output")
    save(fig, out_dir / "dataset_overview")


def basins_and_years_figure(runs: pd.DataFrame, first_year: int, out_dir: Path) -> None:
    """basins_and_years: panels a and b on their own, untitled, the year axis starting at first_year (D54)."""
    early, shown = split_early(runs, first_year)
    fig = plt.figure(figsize=(13, 4.2))
    grid = fig.add_gridspec(1, 2, left=0.08, right=0.97, top=0.95, bottom=0.14, wspace=0.35)
    basins_ax, years_ax = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
    panel_basins(basins_ax, runs)
    panel_years(years_ax, shown, early, first_year)
    save(fig, out_dir / "basins_and_years")
## === END: Figures === ##


## === START: Entry point === ##
def main() -> None:
    """Load the runs (all, or only the included ones), write the tables and draw both figures."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--included", action="store_true",
                        help=f"only the runs in {MANIFEST.name}, written to {INCLUDED_DIR.relative_to(RESULTS)}/")
    args = parser.parse_args()
    first_year = int(load("figures")["FIGURE_OVERVIEW_FIRST_YEAR"])
    runs = load_runs()
    out_dir = OUT_DIR
    if args.included:
        runs, out_dir = included_runs(runs, MANIFEST), INCLUDED_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"{len(runs):,} runs; {runs.assembly_bp.notna().sum():,} with an inventory from 01 -> {out_dir}", flush=True)
    basins, counts = basin_table(runs), count_table(runs)
    basins.to_csv(out_dir / "basin_overview.tsv", sep="\t", index=False, float_format="%.3f")
    counts.to_csv(out_dir / "metadata_counts.tsv", sep="\t", index=False, float_format="%.4f")
    headline_numbers(runs).to_csv(out_dir / "headline_numbers.tsv", sep="\t", index=False)
    overview_figure(runs, out_dir)
    basins_and_years_figure(runs, first_year, out_dir)


if __name__ == "__main__":
    main()
## === END: Entry point === ##
