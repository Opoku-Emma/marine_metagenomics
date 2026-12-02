"""Summary charts of the run metadata: sample types, projects, basins, depth, temperature, variables on hand and the
runs left for modelling, one chart per file with its table, from the filled metadata and data/joined_metadata.csv.

Usage: python -m mfg.figures.metadata_summary --filled FILLED_METADATA_CSV [--joined ...csv] [--outdir ...]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from mfg.common import paths
from mfg.common.plotting import (
    BACKGROUND,
    BASIN_COLORS,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    NEUTRAL_RAMP,
    SAMPLE_TYPE_COLORS,
    TEMPERATURE_SOURCE_COLORS,
    plt,
    save,
    single_chart,
    tidy,
)

## === START: Constants === ##
JOINED_COLUMNS = ["run_accession", "bio_project", "sample_accession", "lat", "lon", "collection_date", "basin",
                  "assembly_bp", "mapped_fraction_raw"]
TYPE_LABELS = {"seawater_metagenome": "Confirmed seawater", "unreviewed": "Unreviewed", "estuarine_water": "Estuarine"}
EXCLUDED = "Not included"
# The satellite reads about 2 C warm for deeper samples, so it stands in for in-situ temperature only down to here.
SURFACE_DEPTH_M = 10
DEPTH_CLASSES = [(10, "0-10 m"), (50, "10-50 m"), (200, "50-200 m"), (1000, "200-1,000 m"), (np.inf, "> 1,000 m")]
NO_DEPTH, NO_BASIN, NO_DATE = "Not reported", "No coordinates", "No date"
FIRST_YEAR = "2009"
PROJECT_SIZES = [(1, "1 run"), (10, "2-10 runs"), (100, "11-100 runs"), (np.inf, "> 100 runs")]
VARIABLES = {
    "depth_max_m": "Sampling depth", "temp_c": "Temperature, in situ", "satellite_sst_c": "Sea surface temperature, satellite",
    "satellite_chlorophyll_mg_m3": "Chlorophyll, satellite", "chlorophyll_biosample": "Chlorophyll, in situ",
    "salinity_biosample": "Salinity", "phosphate_biosample": "Phosphate", "nitrate_biosample": "Nitrate",
    "silicate_biosample": "Silicate", "diss_oxygen_biosample": "Dissolved oxygen",
}
## === END: Constants === ##


## === START: Runs === ##
def load_runs(filled: Path, joined: Path, inclusion: Path) -> pd.DataFrame:
    """One row per run: the filled metadata with assembly size, inclusion, depth class and usable temperature."""
    runs = pd.read_csv(filled, low_memory=False)
    # The filled metadata keeps only its own columns (D72); the ENA and basin fields come from the joined table.
    shared = pd.read_csv(joined, usecols=JOINED_COLUMNS, low_memory=False)
    runs = runs.merge(shared, on="run_accession", how="left", validate="one_to_one")
    included = pd.read_csv(inclusion).set_index("sample_type")["include"].eq("yes")
    runs["included"] = runs["sample_type"].map(included)
    runs["type_label"] = runs["sample_type"].map(TYPE_LABELS).where(runs["included"], EXCLUDED)
    runs["basin"] = runs["basin"].fillna(NO_BASIN)
    runs["depth_class"] = NO_DEPTH
    for limit, label in reversed(DEPTH_CLASSES):
        runs.loc[runs["depth_max_m"] <= limit, "depth_class"] = label
    surface = runs["depth_max_m"] <= SURFACE_DEPTH_M
    runs["temperature_c"] = runs["temp_c"].fillna(runs["satellite_sst_c"].where(surface))
    runs["temperature_source"] = np.select([runs["temp_c"].notna(), runs["temperature_c"].notna()],
                                           ["In situ", "Satellite"], default="")
    runs["year"] = runs["collection_date"].astype(str).str.extract(r"^(\d{4})")[0].fillna(NO_DATE)
    return runs


def by_type(runs: pd.DataFrame, column: str, order=None) -> pd.DataFrame:
    """Runs per value of `column` (rows) and included sample type (columns), rows in `order` or by total."""
    table = pd.crosstab(runs[column], runs["type_label"]).reindex(columns=list(TYPE_LABELS.values()), fill_value=0)
    if order is None:
        order = table.sum(axis=1).sort_values(ascending=False).index
    return table.reindex([o for o in order if o in table.index])
## === END: Runs === ##


## === START: Drawing === ##
def type_color(label: str) -> str:
    """Colour of an included sample type's label."""
    return SAMPLE_TYPE_COLORS[{v: k for k, v in TYPE_LABELS.items()}[label]]


def stacked_bars(ax, table: pd.DataFrame, horizontal: bool = True, totals: bool = True, legend: str = "") -> None:
    """Stacked bars of a rows-by-type table with a white gap between segments, a legend and the total at the end."""
    positions = np.arange(len(table))
    start = np.zeros(len(table))
    for label in table.columns:
        values = table[label].to_numpy()
        if horizontal:
            ax.barh(positions, values, left=start, height=0.62, color=type_color(label), edgecolor=BACKGROUND, lw=1, label=label)
        else:
            ax.bar(positions, values, bottom=start, width=0.7, color=type_color(label), edgecolor=BACKGROUND, lw=1, label=label)
        start += values
    if horizontal:
        ax.set_yticks(positions, table.index)
        ax.invert_yaxis()
        if totals:
            for y, total in zip(positions, start):
                ax.text(total, y, f"  {int(total):,}", va="center", fontsize=8, color=INK_SECONDARY)
            ax.set_xlim(0, start.max() * 1.12)
    else:
        ax.set_xticks(positions, table.index, rotation=90)
    ax.legend(fontsize=8, frameon=False, loc=legend or ("lower right" if horizontal else "upper left"))
    tidy(ax, "x" if horizontal else "y")


def write(table: pd.DataFrame, outdir: Path, name: str, index: bool = True) -> None:
    """The plotted numbers of a chart, beside it."""
    table.to_csv(outdir / f"{name}.tsv", sep="\t", index=index)
## === END: Drawing === ##


## === START: Charts === ##
def sample_types(runs: pd.DataFrame, outdir: Path) -> None:
    """runs_by_sample_type: every sample type, the included ones in colour."""
    counts = runs.groupby(["sample_type", "included"]).size().reset_index(name="runs").sort_values("runs", ascending=False)
    fig, ax = single_chart((8.5, 5), "Runs by sample type",
                           f"All {len(runs):,} runs; coloured types are the {int(runs['included'].sum()):,} the pipeline "
                           "includes, grey ones are left out.", left=0.3, right=0.95, top=0.85, bottom=0.1)
    colors = [SAMPLE_TYPE_COLORS[t] if inc else NEUTRAL_RAMP[2] for t, inc in zip(counts["sample_type"], counts["included"])]
    ax.barh(range(len(counts)), counts["runs"], height=0.62, color=colors)
    ax.set_yticks(range(len(counts)), [TYPE_LABELS.get(t, t.replace("_", " ").capitalize()) for t in counts["sample_type"]])
    ax.invert_yaxis()
    for y, n in enumerate(counts["runs"]):
        ax.text(n, y, f"  {n:,}", va="center", fontsize=8, color=INK_SECONDARY)
    ax.set_xlim(0, counts["runs"].max() * 1.12)
    ax.set_xlabel("Runs", fontsize=9, color=INK_SECONDARY)
    tidy(ax)
    save(fig, outdir / "runs_by_sample_type")
    write(counts, outdir, "runs_by_sample_type", index=False)


def largest_projects(used: pd.DataFrame, outdir: Path, top: int = 15) -> None:
    """largest_projects: the BioProjects with the most included runs, the rest folded into one bar."""
    table = by_type(used, "bio_project")
    titles = used.drop_duplicates("bio_project").set_index("bio_project")["project_title"].fillna("").astype(str)
    head = table.head(top)
    rest = table.iloc[top:]
    labels = [f"{p}  {titles[p][:44]}{'…' if len(titles[p]) > 44 else ''}" for p in head.index]
    shown = pd.concat([head.set_axis(labels), rest.sum().to_frame(f"{len(rest):,} other projects").T])
    fig, ax = single_chart((11, 6.5), "Largest projects among the included runs",
                           f"{len(table):,} BioProjects hold the {len(used):,} included runs; the {top} largest hold "
                           f"{int(head.to_numpy().sum()):,}.", left=0.47, right=0.96, top=0.87, bottom=0.09)
    # The last bar (all other projects) is long, so the legend sits mid-height.
    stacked_bars(ax, shown, legend="center right")
    ax.set_xlabel("Runs", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "largest_projects")
    write(table.assign(project_title=titles.reindex(table.index)), outdir, "runs_by_project")


def project_sizes(used: pd.DataFrame, outdir: Path) -> None:
    """project_sizes: how many projects, and how many runs, sit in projects of each size."""
    size = used.groupby("bio_project").size()
    label = pd.Series(PROJECT_SIZES[-1][1], index=size.index)
    for limit, name in reversed(PROJECT_SIZES):
        label[size <= limit] = name
    table = pd.DataFrame({"projects": size.groupby(label).size(), "runs": size.groupby(label).sum()}).reindex(
        [name for _, name in PROJECT_SIZES], fill_value=0)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
    fig.suptitle("Most projects hold a single run; most runs sit in a few large projects", x=0.02, ha="left",
                 fontsize=13, fontweight="bold", color=INK_PRIMARY)
    for ax, column in zip(axes, ("projects", "runs")):
        ax.barh(range(len(table)), table[column], height=0.6, color=SAMPLE_TYPE_COLORS["seawater_metagenome"])
        for y, n in enumerate(table[column]):
            ax.text(n, y, f"  {n:,}", va="center", fontsize=8, color=INK_SECONDARY)
        ax.set_xlim(0, table[column].max() * 1.18)
        ax.set_yticks(range(len(table)), table.index)
        ax.set_title(column.capitalize(), fontsize=10, color=INK_PRIMARY, loc="left")
        tidy(ax)
    axes[0].invert_yaxis()
    axes[0].set_ylabel("Project size", fontsize=9, color=INK_SECONDARY)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.8, bottom=0.1, wspace=0.12)
    save(fig, outdir / "project_sizes")
    write(table.rename_axis("project_size"), outdir, "project_sizes")


def basins(used: pd.DataFrame, outdir: Path) -> None:
    """runs_by_basin: included runs per ocean basin and sample type."""
    table = by_type(used, "basin")
    fig, ax = single_chart((8.5, 4.2), "Included runs by ocean basin",
                           f"{len(used):,} runs; basin from the ENA coordinates.", left=0.2, right=0.95, top=0.83, bottom=0.13)
    stacked_bars(ax, table)
    ax.set_xlabel("Runs", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "runs_by_basin")
    write(table, outdir, "runs_by_basin")


def depths(used: pd.DataFrame, outdir: Path) -> None:
    """runs_by_depth: included runs per sampling-depth class and sample type."""
    table = by_type(used, "depth_class", [label for _, label in DEPTH_CLASSES] + [NO_DEPTH])
    fig, ax = single_chart((8.5, 4.2), "Included runs by sampling depth",
                           "Deepest reported depth of the sample; satellite values describe the surface only.",
                           left=0.2, right=0.95, top=0.83, bottom=0.13)
    stacked_bars(ax, table)
    ax.set_xlabel("Runs", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "runs_by_depth")
    write(table, outdir, "runs_by_depth")


def years(used: pd.DataFrame, outdir: Path) -> None:
    """runs_by_year: included runs per collection year and sample type."""
    # The few early, scattered years fold into one bar so the axis has no gaps.
    year = used["year"].where((used["year"] == NO_DATE) | (used["year"] >= FIRST_YEAR), f"Before {FIRST_YEAR}")
    table = by_type(used.assign(year=year), "year", [f"Before {FIRST_YEAR}"] + sorted(y for y in year.unique() if y[0] == "2")
                    + [NO_DATE])
    fig, ax = single_chart((10, 4.5), "Included runs by collection year",
                           "Year from the ENA collection date.", left=0.08, right=0.97, top=0.83, bottom=0.2)
    stacked_bars(ax, table, horizontal=False)
    ax.set_ylabel("Runs", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "runs_by_year")
    write(table, outdir, "runs_by_year")


def temperature_ranges(used: pd.DataFrame, outdir: Path) -> None:
    """temperature_by_basin: range, middle half and median of in-situ and satellite temperature per basin."""
    sources = {"In situ": used["temp_c"], "Satellite": used["satellite_sst_c"]}
    order = [b for b in BASIN_COLORS if b in set(used["basin"])]
    rows = []
    for basin in order:
        for source, values in sources.items():
            v = values[used["basin"] == basin].dropna()
            if len(v):
                rows.append({"basin": basin, "source": source, "runs": len(v), "min_c": v.min(), "q25_c": v.quantile(0.25),
                             "median_c": v.median(), "q75_c": v.quantile(0.75), "max_c": v.max()})
    table = pd.DataFrame(rows).round(2)
    fig, ax = single_chart((9, 5.2), "Temperature range by ocean basin",
                           "Thin line: lowest to highest; thick: middle half; dot: median. In situ is at the sampling "
                           "depth, satellite at the surface.", left=0.16, right=0.86, top=0.85, bottom=0.11)
    for i, row in table.iterrows():
        y = order.index(row["basin"]) + (-0.17 if row["source"] == "In situ" else 0.17)
        color = TEMPERATURE_SOURCE_COLORS[row["source"]]
        ax.hlines(y, row["min_c"], row["max_c"], color=color, lw=1.2)
        ax.hlines(y, row["q25_c"], row["q75_c"], color=color, lw=5)
        ax.plot(row["median_c"], y, "o", ms=6, color=BACKGROUND, mec=color, mew=1.6, zorder=3)
        ax.text(1.01, y, f"n = {row['runs']:,}", transform=ax.get_yaxis_transform(), va="center", fontsize=7.5,
                color=INK_MUTED)
    ax.set_yticks(range(len(order)), order)
    ax.invert_yaxis()
    ax.set_xlabel("Temperature (°C)", fontsize=9, color=INK_SECONDARY)
    handles = [plt.Line2D([], [], color=c, lw=5, label=s) for s, c in TEMPERATURE_SOURCE_COLORS.items()]
    ax.legend(handles=handles, fontsize=8, frameon=False, loc="lower left")
    tidy(ax)
    save(fig, outdir / "temperature_by_basin")
    write(table, outdir, "temperature_by_basin", index=False)


def temperature_histograms(used: pd.DataFrame, outdir: Path) -> None:
    """temperature_distribution: included runs per 2 C of in-situ and of satellite temperature."""
    bins = np.arange(-2, 36, 2)
    sources = {"In situ": used["temp_c"].dropna(), "Satellite": used["satellite_sst_c"].dropna()}
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 5.6), sharex=True, sharey=True)
    fig.suptitle("Temperature readings of the included runs", x=0.02, ha="left", fontsize=13, fontweight="bold",
                 color=INK_PRIMARY)
    table = pd.DataFrame({"from_c": bins[:-1], "to_c": bins[1:]})
    for ax, (source, values) in zip(axes, sources.items()):
        counts, _ = np.histogram(values, bins=bins)
        table[source.lower().replace(" ", "_")] = counts
        ax.bar(bins[:-1] + 1, counts, width=1.8, color=TEMPERATURE_SOURCE_COLORS[source])
        ax.set_title(f"{source}: {len(values):,} runs, {values.min():.1f} to {values.max():.1f} °C, median "
                     f"{values.median():.1f} °C", fontsize=9.5, color=INK_PRIMARY, loc="left")
        ax.set_ylabel("Runs", fontsize=9, color=INK_SECONDARY)
        tidy(ax, "y")
    axes[1].set_xlabel("Temperature (°C), 2 °C classes", fontsize=9, color=INK_SECONDARY)
    fig.subplots_adjust(left=0.09, right=0.97, top=0.87, bottom=0.1, hspace=0.3)
    save(fig, outdir / "temperature_distribution")
    write(table, outdir, "temperature_distribution", index=False)


def variables(used: pd.DataFrame, outdir: Path) -> None:
    """variables_available: included runs that carry each environmental variable, by sample type."""
    table = pd.DataFrame({label: used[used[column].notna()].groupby("type_label").size()
                          for column, label in VARIABLES.items()}).T.reindex(columns=list(TYPE_LABELS.values())).fillna(0)
    table = table.astype(int).loc[table.sum(axis=1).sort_values(ascending=False).index]
    fig, ax = single_chart((9.5, 5), "Environmental variables on hand",
                           f"Included runs ({len(used):,}) with a value; in-situ values are as deposited by the submitter.",
                           left=0.33, right=0.95, top=0.85, bottom=0.11)
    stacked_bars(ax, table)
    ax.set_xlabel("Runs with a value", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "variables_available")
    write(table.rename_axis("variable"), outdir, "variables_available")


def modelling_steps(used: pd.DataFrame, outdir: Path) -> None:
    """runs_for_modelling: included runs left after each requirement of a first surface model, by sample type."""
    surface = used["depth_max_m"] <= SURFACE_DEPTH_M
    has_temperature = used["temperature_c"].notna()
    steps = {
        "Included runs": pd.Series(True, index=used.index),
        "With coordinates": used["basin"] != NO_BASIN,
        "With a sampling depth": used["depth_max_m"].notna(),
        f"At {SURFACE_DEPTH_M} m or shallower": surface,
        "… and a temperature": surface & has_temperature,
        "… and satellite chlorophyll": surface & has_temperature & used["satellite_chlorophyll_mg_m3"].notna(),
    }
    table = pd.DataFrame({name: used[mask].groupby("type_label").size() for name, mask in steps.items()}).T
    table = table.reindex(columns=list(TYPE_LABELS.values())).fillna(0).astype(int)
    fig, ax = single_chart((9.5, 4.6), "Runs left for a first surface model",
                           "Each bar adds one requirement. Temperature is in situ, or satellite where there is none. "
                           "No quality filter applied.", left=0.3, right=0.95, top=0.84, bottom=0.12)
    stacked_bars(ax, table)
    ax.set_xlabel("Runs", fontsize=9, color=INK_SECONDARY)
    save(fig, outdir / "runs_for_modelling")
    write(table.rename_axis("requirement"), outdir, "runs_for_modelling")


def assembly_scale(used: pd.DataFrame, outdir: Path) -> None:
    """assembly_scale: included runs by assembly size and by the share of reads that map back to the contigs."""
    size = (used["assembly_bp"].dropna() / 1e6)
    mapped = used["mapped_fraction_raw"].dropna().clip(upper=1)
    panels = [(size, np.logspace(-3, 3.5, 27), "Assembly size (Mbp, log scale)", True, " Mbp"),
              (mapped, np.linspace(0, 1, 21), "Share of raw reads mapping to the contigs", False, "")]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
    fig.suptitle("Assembly size and mapped reads of the included runs", x=0.02, ha="left", fontsize=13,
                 fontweight="bold", color=INK_PRIMARY)
    for ax, (values, bins, label, log, unit) in zip(axes, panels):
        ax.hist(values, bins=bins, color=SAMPLE_TYPE_COLORS["seawater_metagenome"], edgecolor=BACKGROUND, lw=0.6)
        if log:
            ax.set_xscale("log")
        ax.set_title(f"{len(values):,} runs, median {values.median():.3g}{unit}", fontsize=9.5, color=INK_PRIMARY,
                     loc="left")
        ax.set_xlabel(label, fontsize=9, color=INK_SECONDARY)
        ax.set_ylabel("Runs", fontsize=9, color=INK_SECONDARY)
        tidy(ax, "y")
    fig.subplots_adjust(left=0.07, right=0.98, top=0.82, bottom=0.15, wspace=0.22)
    save(fig, outdir / "assembly_scale")
    write(used[["run_accession", "type_label", "assembly_bp", "mapped_fraction_raw"]], outdir, "assembly_scale", index=False)


def headline(runs: pd.DataFrame, used: pd.DataFrame, outdir: Path) -> None:
    """headline_numbers.tsv: the counts and ranges the charts are read against."""
    sea = used[used["sample_type"] == "seawater_metagenome"]
    surface_sea = sea[sea["depth_max_m"] <= SURFACE_DEPTH_M]
    ready = surface_sea[surface_sea["temperature_c"].notna() & surface_sea["satellite_chlorophyll_mg_m3"].notna()]
    rows = [
        ("runs", len(runs)), ("included_runs", len(used)), ("included_projects", used["bio_project"].nunique()),
        ("included_sites", len(used[used["basin"] != NO_BASIN].groupby(["lat", "lon"]))),
        ("included_biosamples", used["sample_accession"].nunique()),
        ("confirmed_seawater_runs", len(sea)), (f"confirmed_seawater_at_{SURFACE_DEPTH_M}m_or_shallower", len(surface_sea)),
        ("of_those_with_temperature_and_satellite_chlorophyll", len(ready)),
        ("of_those_sites", len(ready.groupby(["lat", "lon"]))), ("of_those_projects", ready["bio_project"].nunique()),
        ("in_situ_temperature_runs", int(used["temp_c"].notna().sum())),
        ("in_situ_temperature_min_c", round(used["temp_c"].min(), 2)),
        ("in_situ_temperature_max_c", round(used["temp_c"].max(), 2)),
        ("satellite_sst_runs", int(used["satellite_sst_c"].notna().sum())),
        ("satellite_sst_min_c", round(used["satellite_sst_c"].min(), 2)),
        ("satellite_sst_max_c", round(used["satellite_sst_c"].max(), 2)),
        ("satellite_chlorophyll_runs", int(used["satellite_chlorophyll_mg_m3"].notna().sum())),
        ("satellite_chlorophyll_min_mg_m3", round(used["satellite_chlorophyll_mg_m3"].min(), 4)),
        ("satellite_chlorophyll_median_mg_m3", round(used["satellite_chlorophyll_mg_m3"].median(), 4)),
        ("satellite_chlorophyll_max_mg_m3", round(used["satellite_chlorophyll_mg_m3"].max(), 2)),
    ]
    write(pd.DataFrame(rows, columns=["measure", "value"], dtype=object), outdir, "headline_numbers", index=False)
## === END: Charts === ##


## === START: CLI === ##
def main() -> None:
    """Read the runs, then draw every chart and write its table."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filled", type=Path, required=True, help="filled metadata with sample types and satellite values")
    parser.add_argument("--joined", type=Path, default=paths.JOINED_METADATA)
    parser.add_argument("--inclusion", type=Path, default=paths.SAMPLE_TYPE_INCLUSION)
    parser.add_argument("--outdir", type=Path, default=paths.results_dir("metadata_summary"))
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    runs = load_runs(args.filled, args.joined, args.inclusion)
    used = runs[runs["included"]]
    sample_types(runs, args.outdir)
    for chart in (largest_projects, project_sizes, basins, depths, years, temperature_ranges, temperature_histograms,
                  variables, modelling_steps, assembly_scale):
        chart(used, args.outdir)
    headline(runs, used, args.outdir)


if __name__ == "__main__":
    main()
## === END: CLI === ##
