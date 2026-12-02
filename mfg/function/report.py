"""05's pooled summary (D41, D62): annotation coverage, COG profile, CAZyme and peptidase families and top KOs per
taxonomic group of 04's calls, with fungal-flagged proteins as a subset row; tables, functional_overview, cog_profile.

Usage: python -m mfg.function.report --manifest M --output-root O --triage-root T --results-root S
"""

import argparse
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

from mfg.common.io import manifest_ids
from mfg.common.plotting import (
    BACKGROUND,
    GRID_COLOR,
    GROUP_COLORS,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    plt,
    save,
    single_chart,
)
from mfg.common.taxonomy import GROUPS, group_of, is_fungal, parse_lineage

SURFACE = BACKGROUND

## === START: Constants === ##
# The fungal flag as a subset of Eukaryotes, counted beside the groups (D62).
EUKARYOTES, FUNGAL_FLAGGED = "Eukaryotes", "Fungal-flagged (within Eukaryotes)"
REPORT_GROUPS = GROUPS + (FUNGAL_FLAGGED,)
COLUMNS = ["protein_id", "seed_ortholog", "COG_category", "Preferred_name", "KEGG_ko", "EC", "dbcan_families",
           "merops_family", "merops_class"]
MEASURES = {"eggnog": "eggNOG hit", "ko": "KEGG KO", "cog": "COG category", "ec": "EC number",
            "dbcan": "dbCAN family", "merops": "MEROPS peptidase", "merops_inhibitor": "MEROPS inhibitor"}
COG_NAMES = {
    "J": "Translation, ribosomal structure and biogenesis", "A": "RNA processing and modification",
    "K": "Transcription", "L": "Replication, recombination and repair", "B": "Chromatin structure and dynamics",
    "D": "Cell cycle control, cell division, chromosome partitioning", "Y": "Nuclear structure",
    "V": "Defense mechanisms", "T": "Signal transduction mechanisms", "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility", "Z": "Cytoskeleton", "W": "Extracellular structures",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones", "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion", "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism", "R": "General function prediction only",
    "S": "Function unknown",
}
CAZY_CLASSES = {"GH": "glycoside hydrolases", "GT": "glycosyltransferases", "PL": "polysaccharide lyases",
                "CE": "carbohydrate esterases", "AA": "auxiliary activities", "CBM": "carbohydrate-binding modules"}
MEROPS_TYPES = {"A": "aspartic", "C": "cysteine", "G": "glutamic", "M": "metallo", "N": "asparagine",
                "P": "mixed", "S": "serine", "T": "threonine", "U": "unknown", "I": "inhibitor"}
## === END: Constants === ##


## === START: Parsing === ##
def items(value, sep=","):
    """Non-empty entries of an eggNOG / dbCAN list field ("-" and blank mean none)."""
    if not isinstance(value, str) or value in ("", "-"):
        return []
    return [v for v in value.split(sep) if v and v != "-"]


def cazy_families(value):
    """dbCAN families of one protein, subfamilies folded into their family (AA1_2 -> AA1), each once."""
    return sorted({re.sub(r"_\d+$", "", f) for f in items(value)})


def cazy_class(family):
    """CAZy class prefix of a family (GH, GT, ...), or "other"."""
    prefix = re.match(r"[A-Z]+", family)
    return prefix.group(0) if prefix and prefix.group(0) in CAZY_CLASSES else "other"


def assembly_table(assembly_id, function_root, triage_root):
    """One row per protein: 05's fields, 04's group and the fungal flag."""
    function = pd.read_csv(function_root / assembly_id / "functional_annotation" / "function_summary.tsv", sep="\t",
                           usecols=COLUMNS, dtype=str, keep_default_na=False, quoting=3)
    calls = pd.read_csv(triage_root / assembly_id / "taxonomic_triage" / "taxonomy_assignments.tsv", sep="\t",
                        header=None, usecols=[0, 1, 4], names=["protein_id", "taxid", "lineage"],
                        dtype={"protein_id": str, "taxid": int, "lineage": str}, keep_default_na=False)
    if len(calls) != len(function) or set(calls["protein_id"]) != set(function["protein_id"]):
        sys.exit(f"[{assembly_id}] ERROR: 04 has {len(calls):,} proteins and 05 {len(function):,}, "
                 "or their IDs differ.")
    lineages = [parse_lineage(lin) for lin in calls["lineage"]]
    calls["group"] = [group_of(t, lin) for t, lin in zip(calls["taxid"], lineages)]
    calls["fungal_group"] = [FUNGAL_FLAGGED if is_fungal(t, lin) else "" for t, lin in zip(calls["taxid"], lineages)]
    return function.merge(calls[["protein_id", "group", "fungal_group"]], on="protein_id")
## === END: Parsing === ##


## === START: Counting === ##
class Tally:
    """Counters per report group, filled one assembly at a time."""

    def __init__(self):
        self.measures = defaultdict(Counter)
        self.cog, self.cazy, self.cazy_class = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
        self.merops, self.ko = defaultdict(Counter), defaultdict(Counter)
        self.ko_names = defaultdict(Counter)

    def add(self, table):
        """Count one assembly's proteins under its 04 group and, when fungal-flagged, under the flag row too."""
        flags = pd.DataFrame({
            "eggnog": table["seed_ortholog"] != "",
            "ko": table["KEGG_ko"].map(lambda v: bool(items(v))).astype(bool),
            "cog": ~table["COG_category"].isin(["", "-"]),
            "ec": table["EC"].map(lambda v: bool(items(v))).astype(bool),
            "dbcan": table["dbcan_families"] != "",
            "merops": table["merops_class"] == "peptidase",
            "merops_inhibitor": table["merops_class"] == "inhibitor",
        })
        for column in ("group", "fungal_group"):
            for group, rows in table.groupby(column):
                if not group:
                    continue
                m = self.measures[group]
                m["proteins"] += len(rows)
                for name in MEASURES:
                    m[name] += int(flags.loc[rows.index, name].sum())
                for value in rows["COG_category"]:
                    if value not in ("", "-"):
                        self.cog[group].update(set(value))
                for value in rows["dbcan_families"]:
                    families = cazy_families(value)
                    self.cazy[group].update(families)
                    self.cazy_class[group].update({cazy_class(f) for f in families})
                self.merops[group].update(f for f in rows["merops_family"] if f)
                for kos, name in zip(rows["KEGG_ko"], rows["Preferred_name"]):
                    for ko in items(kos):
                        ko = ko.removeprefix("ko:")
                        self.ko[group][ko] += 1
                        if name not in ("", "-"):
                            self.ko_names[ko][name] += 1

    def per_thousand(self, group, count):
        """`count` per 1,000 proteins of `group`."""
        return round(1000 * count / self.measures[group]["proteins"], 3) if self.measures[group]["proteins"] else 0.0
## === END: Counting === ##


## === START: Tables === ##
def group_table(tally):
    """Share of each group's proteins with each annotation type."""
    rows = []
    for group in REPORT_GROUPS:
        m = tally.measures[group]
        row = {"group": group, "proteins": m["proteins"]}
        for name in MEASURES:
            row[f"pct_{name}"] = round(100 * m[name] / m["proteins"], 2) if m["proteins"] else 0.0
        rows.append(row)
    return pd.DataFrame(rows)


def cog_table(tally):
    """Proteins per COG letter and group, and their share of the group's COG-assigned proteins."""
    rows = []
    for group in REPORT_GROUPS:
        assigned = tally.measures[group]["cog"]
        for letter, name in COG_NAMES.items():
            n = tally.cog[group][letter]
            rows.append({"group": group, "cog": letter, "category": name, "proteins": n,
                         "pct_of_cog_assigned": round(100 * n / assigned, 2) if assigned else 0.0})
    return pd.DataFrame(rows)


def family_table(tally, counters, label, kind_of):
    """Long table: family, its class or type, group, proteins, per 1,000 proteins of the group."""
    families = sorted(set().union(*(counters[g] for g in REPORT_GROUPS)))
    rows = [{label: f, "class": kind_of(f), "group": g, "proteins": counters[g][f],
             "per_1000_proteins": tally.per_thousand(g, counters[g][f])}
            for f in families for g in REPORT_GROUPS]
    # Named columns keep the table usable when no protein has a family (e.g. a few small assemblies, no CAZymes).
    return pd.DataFrame(rows, columns=[label, "class", "group", "proteins", "per_1000_proteins"])


def wide(long, label, value="per_1000_proteins"):
    """A long family table as family x group."""
    return long.pivot(index=label, columns="group", values=value).reindex(columns=list(REPORT_GROUPS)).fillna(0)


def ko_table(tally, n=50):
    """The top KOs of eukaryotic calls, per 1,000 proteins of the eukaryotes, the fungal-flagged and the bacteria."""
    shown = (EUKARYOTES, FUNGAL_FLAGGED, "Bacteria")
    rows = []
    for ko, _ in tally.ko[EUKARYOTES].most_common(n):
        name = tally.ko_names[ko].most_common(1)[0][0] if tally.ko_names[ko] else ""
        rows.append({"ko": ko, "name": name,
                     **{f"{group} per 1,000": tally.per_thousand(group, tally.ko[group][ko]) for group in shown}})
    # Ties sorted by KO so the table does not depend on counter order.
    return pd.DataFrame(rows, columns=["ko", "name"] + [f"{g} per 1,000" for g in shown]).sort_values(
        [f"{EUKARYOTES} per 1,000", "ko"], ascending=[False, True])


def overall_table(groups):
    """Share of all proteins with each annotation type, over the groups (the flag row is a subset, so left out)."""
    total = groups[groups["group"].isin(GROUPS)]
    proteins = int(total["proteins"].sum())
    rows = [{"measure": "proteins", "value": proteins}]
    rows += [{"measure": f"pct_{name}",
              "value": round((total[f"pct_{name}"] * total["proteins"]).sum() / proteins, 2) if proteins else 0.0}
             for name in MEASURES]
    # dtype=object keeps the protein count whole beside the percentages.
    return pd.DataFrame(rows, dtype=object)
## === END: Tables === ##


## === START: Figure === ##
def bar_style(group):
    """(face, edge, hatch) for a group: its group colour, grey for the groups without one."""
    color = GROUP_COLORS.get(group, INK_MUTED)
    return color, color, None


def style_axis(ax, title):
    """Left title, muted ticks, light x grid, no top/right spines."""
    ax.set_title(title, fontsize=10, color=INK_PRIMARY, loc="left")
    ax.tick_params(colors=INK_SECONDARY, labelsize=7.5)
    ax.grid(axis="x", color=GRID_COLOR, lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def plot_overview(groups, cazy_class_wide, cazy_wide, out_base):
    """functional_overview: (a) annotated shares, (b) CAZy classes, (c) top eukaryotic CAZy families."""
    fig = plt.figure(figsize=(13, 9.5))
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.1])
    # The family panel has the most rows, so it takes the full height on the right.
    a, b, c = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[:, 1])

    # (a) Share with an eggNOG hit (pale, wide) and a KEGG KO (solid, narrow) per group.
    shown = groups[groups["group"].isin(GROUPS)].iloc[::-1].reset_index(drop=True)
    for i, row in shown.iterrows():
        face, edge, hatch = bar_style(row["group"])
        a.barh(i, row["pct_eggnog"], height=0.7, color=face, alpha=0.35, edgecolor="none")
        a.barh(i, row["pct_ko"], height=0.32, color=face, edgecolor=edge, hatch=hatch, lw=0.6)
        a.text(row["pct_eggnog"] + 1, i, f"{row['pct_eggnog']:.0f}% / {row['pct_ko']:.0f}%  (n={row['proteins']:,})",
               va="center", fontsize=7, color=INK_SECONDARY)
    a.set_yticks(range(len(shown)), shown["group"], fontsize=7.5)
    a.set_xlim(0, 135)
    a.set_xticks(range(0, 101, 20))
    a.set_xlabel("% of the group's proteins", fontsize=8, color=INK_SECONDARY)
    style_axis(a, "a  Annotated: eggNOG hit (wide, pale) / KEGG KO (narrow)")

    # (b) CAZy classes per 1,000 proteins.
    classes = list(CAZY_CLASSES)
    shown_groups = (EUKARYOTES, "Bacteria", "Archaea", "Viruses")
    height = 0.8 / len(shown_groups)
    for k, group in enumerate(shown_groups):
        face, edge, hatch = bar_style(group)
        b.barh([i + (k - len(shown_groups) / 2 + 0.5) * height for i in range(len(classes))],
               cazy_class_wide.reindex(classes)[group].fillna(0), height=height * 0.9, color=face,
               edgecolor=edge, hatch=hatch, lw=0.5, label=group)
    b.set_yticks(range(len(classes)), [f"{k} ({v})" for k, v in CAZY_CLASSES.items()], fontsize=7.5)
    b.invert_yaxis()
    b.set_xlabel("Proteins with a family of the class, per 1,000 proteins of the group", fontsize=8,
                 color=INK_SECONDARY)
    b.legend(fontsize=7.5, frameon=False, loc="lower right")
    style_axis(b, "b  CAZyme classes (dbCAN)")

    # (c) Top CAZy families of eukaryotic calls, against bacterial calls.
    top = cazy_wide.sort_values(EUKARYOTES, ascending=False).head(15)
    ys = range(len(top))
    c.hlines(ys, top["Bacteria"], top[EUKARYOTES], color="#d4d2cb", lw=1.2, zorder=1)
    for group in (EUKARYOTES, "Bacteria"):
        face, _, _ = bar_style(group)
        c.scatter(top[group], ys, s=26, color=face, edgecolors=SURFACE, linewidths=0.6, zorder=3, label=group)
    c.set_yticks(list(ys), top.index, fontsize=7.5)
    c.invert_yaxis()
    c.set_xlabel("Proteins with the family, per 1,000 proteins of the group", fontsize=8, color=INK_SECONDARY)
    c.legend(fontsize=7.5, frameon=False, loc="lower right")
    style_axis(c, "c  Top CAZyme families in eukaryotic calls")

    fig.suptitle("Functional annotation of the predicted eukaryotic-contig proteins, by taxonomic call",
                 fontsize=11.5, color=INK_PRIMARY, x=0.01, ha="left")
    fig.tight_layout()
    save(fig, out_base)


def plot_cog(cog, out_base):
    """cog_profile: share of COG-assigned proteins per category, grouped bars sorted by the eukaryotic calls."""
    fig, ax = single_chart((10, 8.5), "COG functional categories by taxonomic call",
                           "Share of each group's COG-assigned proteins; sorted by the eukaryotic calls.",
                           left=0.4, right=0.97, top=0.88, bottom=0.08)
    # S (function unknown) is ~25-30% everywhere and would squash the axis, so it is given as text instead.
    cog_groups = (EUKARYOTES, "Bacteria", "Archaea")
    shares = cog.pivot(index="cog", columns="group", values="pct_of_cog_assigned")
    letters = list(shares.reindex([c for c in COG_NAMES if c != "S"])[EUKARYOTES]
                   .sort_values(ascending=False, kind="stable").index)
    height = 0.8 / len(cog_groups)
    for k, group in enumerate(cog_groups):
        face, _, _ = bar_style(group)
        ax.barh([i + (k - 1) * height for i in range(len(letters))], shares.loc[letters, group],
                height=height * 0.9, color=face, edgecolor="none", label=group)
    ax.set_yticks(range(len(letters)), [f"{c}  {COG_NAMES[c]}" for c in letters], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("% of the group's COG-assigned proteins (a protein can have several)", fontsize=8,
                  color=INK_SECONDARY)
    ax.legend(fontsize=7.5, frameon=False, loc="center right")
    ax.text(0.98, 0.02, "Not shown, S (function unknown):\n"
            + "   ".join(f"{g} {shares.loc['S', g]:.0f}%" for g in cog_groups),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=INK_SECONDARY)
    style_axis(ax, "")
    save(fig, out_base)
## === END: Figure === ##


## === START: Entry point === ##
def main() -> None:
    """Tally every annotated assembly, then write the tables and figures."""
    parser = argparse.ArgumentParser(description="Stage 05 pooled summary.")
    for name in ("manifest", "output-root", "triage-root", "results-root"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    manifest, function_root, triage_root = args.manifest, args.output_root, args.triage_root
    results_root = args.results_root

    tally, assemblies = Tally(), []
    ids = [a for a in manifest_ids(manifest)
           if (function_root / a / "functional_annotation" / "function_summary.tsv").is_file()]
    for i, assembly_id in enumerate(ids, 1):
        table = assembly_table(assembly_id, function_root, triage_root)
        tally.add(table)
        fungal = table[table["fungal_group"] == FUNGAL_FLAGGED]
        assemblies.append({
            "assembly_id": assembly_id, "proteins": len(table), "fungal_calls": len(fungal),
            "pct_eggnog": round(100 * (table["seed_ortholog"] != "").mean(), 2) if len(table) else 0.0,
            "pct_ko": round(100 * table["KEGG_ko"].map(lambda v: bool(items(v))).astype(bool).mean(), 2)
            if len(table) else 0.0,
            "fungal_with_ko": int(fungal["KEGG_ko"].map(lambda v: bool(items(v))).astype(bool).sum()),
            "fungal_cazymes": int((fungal["dbcan_families"] != "").sum()),
            "fungal_peptidases": int((fungal["merops_class"] == "peptidase").sum()),
        })
        if i % 500 == 0:
            print(f"{i:,} of {len(ids):,} assemblies read.", flush=True)

    results_root.mkdir(parents=True, exist_ok=True)
    groups = group_table(tally)
    cog = cog_table(tally)
    cazy = family_table(tally, tally.cazy, "family", cazy_class)
    cazy_classes = family_table(tally, tally.cazy_class, "class_name", lambda c: CAZY_CLASSES.get(c, "other"))
    merops = family_table(tally, tally.merops, "family", lambda f: MEROPS_TYPES.get(f[:1], "unknown"))
    overall = overall_table(groups)
    groups.to_csv(results_root / "annotation_by_group.tsv", sep="\t", index=False)
    overall.to_csv(results_root / "annotation_overall.tsv", sep="\t", index=False)
    cog.to_csv(results_root / "cog_by_group.tsv", sep="\t", index=False)
    cazy.to_csv(results_root / "cazy_families.tsv", sep="\t", index=False)
    merops.to_csv(results_root / "peptidase_families.tsv", sep="\t", index=False)
    ko_table(tally).to_csv(results_root / "top_kos.tsv", sep="\t", index=False)

    plot_overview(groups, wide(cazy_classes, "class_name"), wide(cazy, "family"), results_root / "functional_overview")
    plot_cog(cog, results_root / "cog_profile")
    pd.DataFrame(assemblies).to_csv(results_root / "assembly_summary.tsv", sep="\t", index=False)
    print(f"Wrote the summary for {len(ids):,} assemblies ({int(overall.loc[0, 'value']):,} proteins) "
          f"to {results_root}.", flush=True)


if __name__ == "__main__":
    main()
## === END: Entry point === ##
