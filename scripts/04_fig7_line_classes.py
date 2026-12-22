"""LINE-1 (Supplementary Figs. 2 and 3): the three L1Base classes (L1FLI, L1ORF2, L1FLnI) through the analysis steps.

LINE-1 loci have no proviral structure, and 98% belong to one class, so a composition bar is
uninformative. Instead each class is followed separately:
  a  share of the class's annotated loci remaining after each step (line plot)
  b  share of the class's high-confidence loci associated with each cancer type (number of loci above bars)

Usage: python 04_fig7_line_classes.py [output folder, default TARGET_Analysis]
Output: figures/Fig7_LINE_L1Base_classes, Fig7_LINE_class_composition and
        Fig7b_LINE_class_composition_by_cancer_type (.pdf, .png; the last two in the HERV Fig 7 bar style); tables/Fig7_LINE_class_by_step.tsv,
        Fig7_LINE_class_by_cancer_type.tsv, Fig7_LINE_class_enrichment_fisher.tsv
"""

import os
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import fisher_exact

BASE = Path(os.environ.get("TARGET_TE_BASE", "."))
GTF = BASE / "annotation" / "TE_HERV_L1.hg38.nochr.gtf"   # combined Telescope HERV and L1Base annotation
OUT_ROOT = sys.argv[1] if len(sys.argv) > 1 else "TARGET_Analysis"
OUTDIR = BASE / OUT_ROOT / "LINE" / "Output"
TABLES, FIGURES = OUTDIR / "tables", OUTDIR / "figures"

CLASSES = ["L1FLI", "L1ORF2", "L1FLnI"]
CLASS_NAME = {"L1FLI": "L1FLI, full-length intact", "L1ORF2": "L1ORF2, ORF2 intact",
              "L1FLnI": "L1FLnI, full-length non-intact"}
CLASS_COL = {"L1FLI": "#f47230", "L1ORF2": "#00b894", "L1FLnI": "#257de0"}
STEPS = ["Annotated", "In count\nmatrix", "Expressed", "High-\nconfidence", "Cancer-type-\nassociated"]
TYPE_ORDER = ["AML", "ALL", "NBL", "WT", "OS", "RT", "CCSK"]
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"


def annotated_classes():
    """L1Base class of every annotated LINE-1 locus (the count matrix lacks loci with no alignment)."""
    classes = {}
    with GTF.open() as gtf:
        for line in gtf:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or fields[1] != "l1base":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', fields[8]))
            classes[attrs["gene_id"]] = attrs["category"]
    return pd.Series(classes)


def composition_figure(rows, footnote, name, bold=(), separator_after=None):
    """Stacked bars in the style of the HERV Fig 7: one row per locus set, segments = L1Base class.

    rows: list of (key, label, note, Series of class per locus). Because one class holds about 98% of
    loci, the shares of the two small classes are also written under each row label.
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    order = ["L1FLnI", "L1FLI", "L1ORF2"]
    row_h = 0.56
    height = 1.7 + row_h * len(rows)
    fig = plt.figure(figsize=(10, height), facecolor="#ebebeb")
    fig.add_artist(Rectangle((0.015, 0.53 / height), 0.97, 1 - 0.65 / height, transform=fig.transFigure,
                             facecolor="white", edgecolor="black", linewidth=2.4, zorder=-1))
    fig.text(0.045, 1 - 0.48 / height, "LINE-1 class (L1Base)", fontsize=16, weight="bold")
    handles = [Line2D([], [], linestyle="none", marker="s", markersize=13, color=CLASS_COL[c]) for c in order]
    fig.legend(handles, [CLASS_NAME[c] for c in order], loc="upper left",
               bbox_to_anchor=(0.038, 1 - 0.56 / height), ncol=3, frameon=False, fontsize=11,
               handlelength=1.3, handletextpad=0.55, columnspacing=1.4)
    ax = fig.add_axes((0.39, 0.67 / height, 0.56, row_h * len(rows) / height))
    ax.set(xlim=(0, 100), ylim=(len(rows) - 0.5, -0.5))
    ax.axis("off")
    out = []
    for y, (key, label, note, classes) in enumerate(rows):
        counts = classes.value_counts().reindex(order, fill_value=0)
        pct = 100 * counts / counts.sum()
        ax.text(-61.6, y + 0.07, label, va="bottom", fontsize=11, weight="bold" if key in bold else "normal",
                clip_on=False)
        ax.text(-61.6, y + 0.12, f"n = {counts.sum():,}{note};  L1FLI {pct['L1FLI']:.1f}%, L1ORF2 {pct['L1ORF2']:.1f}%",
                va="top", fontsize=9.5, color="#595955", clip_on=False)
        left = 0
        for cls in order:
            ax.barh(y, pct[cls], left=left, height=0.66, color=CLASS_COL[cls], edgecolor="white", linewidth=0.9)
            if pct[cls] >= 5:
                ax.text(left + pct[cls] / 2, y, f"{pct[cls]:.0f}%", color="white", ha="center", va="center",
                        fontsize=11, weight="bold")
            left += pct[cls]
            out.append((name, key, cls, counts[cls], counts.sum(), pct[cls]))
        if separator_after == key:
            ax.plot([-61.6, 100], [y + 0.5, y + 0.5], color="#c2c2c2", linewidth=0.8, clip_on=False)
    fig.text(0.025, 0.26 / height, footnote, fontsize=9, style="italic", va="center")
    fig.savefig(FIGURES / f"{name}.pdf")
    fig.savefig(FIGURES / f"{name}.png", dpi=300)
    plt.close(fig)
    return out


def main():
    annotated = annotated_classes()
    in_matrix = pd.read_csv(BASE / "merged" / "TARGET_line_loci.tsv", sep="\t").set_index("locus").family
    bio = pd.read_csv(TABLES / "03_biological_filtering_loci.tsv", sep="\t")
    hc = pd.read_csv(TABLES / "04_high_confidence_loci.tsv", sep="\t")
    assoc = pd.read_csv(TABLES / "05_cancer_type_associated_loci.tsv", sep="\t")
    assoc = assoc[assoc.cancer_type_associated]
    if not in_matrix.index.isin(annotated.index).all() or not (annotated[in_matrix.index] == in_matrix).all():
        raise ValueError("Count-matrix loci do not match the L1Base classes in the GTF")

    sets = [annotated, in_matrix,
            in_matrix[bio.locus[bio.pass_biological_filter]],
            in_matrix[hc.locus[hc.high_confidence]],
            in_matrix[assoc.locus]]
    steps = pd.DataFrame({s.replace("\n", " ").replace("- ", "-"): x.value_counts().reindex(CLASSES, fill_value=0)
                          for s, x in zip(STEPS, sets)})
    step_pct = 100 * steps.div(steps["Annotated"], axis=0)

    types = [t for t in TYPE_ORDER if t in set(assoc.top_cancer_type)]
    by_type = pd.crosstab(in_matrix[assoc.locus].values, assoc.top_cancer_type.values) \
        .reindex(index=CLASSES, columns=types, fill_value=0)
    n_hc = steps["High-confidence"]
    type_pct = 100 * by_type.div(n_hc, axis=0)

    # Is any class over- or under-represented among associated loci? (Fisher, vs the rest of each reference set)
    fisher = []
    for ref_name, ref in (("all_annotated", annotated), ("high_confidence", sets[3])):
        target = ref.index.isin(assoc.locus)
        for cls in CLASSES:
            with_cls = (ref == cls).values
            table = [[int((target & with_cls).sum()), int((target & ~with_cls).sum())],
                     [int((~target & with_cls).sum()), int((~target & ~with_cls).sum())]]
            odds, p = fisher_exact(table)
            fisher.append((ref_name, cls, *table[0], *table[1], odds, p))
    fisher = pd.DataFrame(fisher, columns=["reference", "class", "assoc_with", "assoc_without",
                                           "rest_with", "rest_without", "odds_ratio", "pvalue"])

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 6), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.22})

    x = range(len(STEPS))
    for row, cls in enumerate(CLASSES):
        ax1.plot(x, step_pct.loc[cls], marker="o", markersize=7, linewidth=2.2, color=CLASS_COL[cls],
                 label=f"{CLASS_NAME[cls]}", clip_on=False, zorder=3)
        # Loci per step, written as one coloured row per class under the axis.
        ax1.text(-0.03, -0.215 - 0.062 * row, cls, transform=ax1.transAxes, ha="right", va="center",
                 fontsize=9, color=CLASS_COL[cls], weight="bold")
        for i in x:
            ax1.text(i, -0.215 - 0.062 * row, f"{steps.loc[cls].iloc[i]:,}", transform=ax1.get_xaxis_transform(),
                     ha="center", va="center", fontsize=9, color=CLASS_COL[cls], weight="bold")
    ax1.set(ylim=(0, 105), xlim=(-0.25, len(STEPS) - 0.65), ylabel="Loci remaining (% of annotated loci in the class)")
    ax1.set_xticks(list(x), STEPS)
    ax1.yaxis.grid(True, color=GRID)
    ax1.set_axisbelow(True)
    ax1.legend(frameon=False, loc="lower left", fontsize=9.5)
    ax1.set_title("LINE-1 loci remaining after each step, by L1Base class", loc="left", fontsize=12,
                  weight="bold", color=INK)

    width = 0.26
    for k, cls in enumerate(CLASSES):
        xs = [i + (k - 1) * width for i in range(len(types))]
        ax2.bar(xs, type_pct.loc[cls], width=width * 0.92, color=CLASS_COL[cls],
                label=f"{cls} ({n_hc[cls]:,} high-confidence)")
        for xi, pct, n in zip(xs, type_pct.loc[cls], by_type.loc[cls]):
            ax2.text(xi, pct + 0.4, f"{n}", ha="center", va="bottom", fontsize=8.5, color=INK)
    ax2.set_xticks(range(len(types)), types)
    ax2.set(ylabel="Associated loci (% of high-confidence loci in the class)",
            ylim=(0, max(30, type_pct.values.max() * 1.15)))
    ax2.yaxis.grid(True, color=GRID)
    ax2.set_axisbelow(True)
    ax2.legend(frameon=False, loc="upper right", fontsize=9.5)
    ax2.set_title("Cancer-type-associated LINE-1 loci by top cancer type", loc="left", fontsize=12,
                  weight="bold", color=INK)
    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.07, 0.012, "Numbers under panel a and above the bars are loci. L1FLI and L1ORF2 are small classes (146 and 107 annotated "
             "loci), so their percentages rest on few loci.", fontsize=9, style="italic", color=INK2)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.92, bottom=0.30)
    fig.savefig(FIGURES / "Fig7_LINE_L1Base_classes.pdf")
    fig.savefig(FIGURES / "Fig7_LINE_L1Base_classes.png", dpi=300)
    plt.close(fig)

    comp = composition_figure(
        [("annotated", "All annotated", "", annotated), ("tested", "High-confidence", " tested", sets[3]),
         ("associated", "Cancer-type-associated", "", sets[4])],
        f"L1Base LINE-1 annotation; TARGET samples ({OUT_ROOT.replace('TARGET_Analysis', '').strip('_').replace('_', ', ') or 'full cohort'}). "
        "Segments under 5% are unlabelled.", "Fig7_LINE_class_composition", bold={"associated"})
    type_name = {"AML": "Acute myeloid leukemia", "ALL": "Acute lymphoblastic leukemia", "NBL": "Neuroblastoma",
                 "WT": "Wilms tumor", "OS": "Osteosarcoma", "RT": "Rhabdoid tumor",
                 "CCSK": "Clear cell sarcoma of kidney"}
    comp += composition_figure(
        [("annotated", "All annotated", "", annotated)]
        + [(t, f"{t}, {type_name[t]}", " associated", in_matrix[assoc.locus[assoc.top_cancer_type == t]])
           for t in types],
        "Cancer-type-associated LINE-1 loci, assigned to the cancer type with the highest mean. "
        "Segments under 5% are unlabelled.", "Fig7b_LINE_class_composition_by_cancer_type",
        separator_after="annotated")
    pd.DataFrame(comp, columns=["figure", "row", "class", "loci", "n", "percent"]) \
        .to_csv(TABLES / "Fig7_LINE_class_composition.tsv", sep="\t", index=False)

    pd.concat([steps.add_prefix("n: "), step_pct.round(2).add_prefix("%: ")], axis=1) \
        .rename_axis("class").to_csv(TABLES / "Fig7_LINE_class_by_step.tsv", sep="\t")
    pd.concat([by_type.add_prefix("n: "), type_pct.round(2).add_prefix("% of HC: ")], axis=1) \
        .rename_axis("class").to_csv(TABLES / "Fig7_LINE_class_by_cancer_type.tsv", sep="\t")
    fisher.to_csv(TABLES / "Fig7_LINE_class_enrichment_fisher.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(steps, step_pct.round(1), by_type, type_pct.round(1), fisher.round(3), sep="\n\n")


if __name__ == "__main__":
    main()
