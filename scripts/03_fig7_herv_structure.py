"""HERV family and proviral structure by locus set (Supplementary Fig. 1 and Supplementary Table 1).

Usage: python 03_fig7_herv_structure.py [output folder, default TARGET_Analysis]

Fig7_HERV_family_and_structure            all annotated / high-confidence / cancer-type-associated
Fig7b_HERV_family_and_structure_by_cancer_type   associated loci split by their top cancer type
Tables: Fig7_composition.tsv, Fig7_enrichment_fisher.tsv, Fig7_locus_annotation.tsv
"""

import os
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE = Path(os.environ.get("TARGET_TE_BASE", "."))
GTF = BASE / "annotation" / "HG38_HERV_all_families_telescope_ann.gtf"
OUT_ROOT = sys.argv[1] if len(sys.argv) > 1 else "TARGET_Analysis"
OUTDIR = BASE / OUT_ROOT / "HERV" / "Output"
TABLES, FIGURES = OUTDIR / "tables", OUTDIR / "figures"

FAMILY = {"levels": ["ERV1", "ERVL", "ERVK", "Other"], "title": "HERV family",
          "fills": ["#257de0", "#f47230", "#00b894", "#d5d4cc"],
          "inks": ["white", "white", "black", "black"], "markers": ["s"] * 4}
STRUCTURE = {"levels": ["prototype", "oneside", "internal", "other"], "title": "Proviral structure",
             "fills": ["#3a3937", "#706f69", "#9e9d95", "#d5d4cc"],
             "inks": ["white", "white", "black", "black"],
             "markers": [r"$\bf{|\!\blacksquare\!|}$", r"$\bf{|\!\blacksquare}$", "s", "s"]}
TYPE_ORDER = ["AML", "ALL", "NBL", "WT", "OS", "RT", "CCSK"]
TYPE_NAME = {"AML": "Acute myeloid leukemia", "ALL": "Acute lymphoblastic leukemia",
             "NBL": "Neuroblastoma", "WT": "Wilms tumor", "OS": "Osteosarcoma",
             "RT": "Rhabdoid tumor", "CCSK": "Clear cell sarcoma of kidney"}
ROW_H = 0.56


def read_annotation():
    """One row per GTF locus: structure category (gene line) and majority repFamily (exon lines)."""
    category, families = {}, {}
    with GTF.open() as gtf:
        for line in gtf:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', fields[8]))
            if fields[2] == "gene":
                if attrs["gene_id"] in category:
                    raise ValueError(f"Duplicate gene line for {attrs['gene_id']}")
                category[attrs["gene_id"]] = attrs["category"]
            elif fields[2] == "exon":
                families.setdefault(attrs["gene_id"], []).append(attrs.get("repFamily"))
    ann = pd.DataFrame({"category_raw": pd.Series(category)})
    ann["repFamily_raw"] = pd.Series({k: pd.Series(v).value_counts().index[0] for k, v in families.items()})
    ann["family"] = ann.repFamily_raw.where(ann.repFamily_raw.isin(FAMILY["levels"][:3]), "Other")
    ann["structure"] = ann.category_raw.where(ann.category_raw.isin(STRUCTURE["levels"][:3]), "other")
    ann.index.name = "locus"
    return ann


def composition(ann, loci, row, label, note):
    rows = []
    for var, spec in (("family", FAMILY), ("structure", STRUCTURE)):
        counts = ann.loc[loci, var].value_counts().reindex(spec["levels"], fill_value=0)
        for level, count in counts.items():
            rows.append((row, label, note, var, level, count, len(loci),
                         100 * count / len(loci) if len(loci) else float("nan")))
    return rows


def enrichment(ann, target, background, target_name, background_name):
    """Fisher's exact test of target loci against the rest of the background set."""
    rest = background.difference(target)
    rows = []
    for var in ("repFamily_raw", "category_raw"):
        block = []
        for level in sorted(ann.loc[background, var].dropna().unique()):
            a = int((ann.loc[target, var] == level).sum())
            c = int((ann.loc[rest, var] == level).sum())
            b, d = len(target) - a, len(rest) - c
            odds, p = fisher_exact([[a, b], [c, d]])
            block.append([target_name, background_name, var.replace("_raw", ""), level, a, b, c, d, odds, p])
        padj = multipletests([r[-1] for r in block], method="fdr_bh")[1]
        rows += [r + [q] for r, q in zip(block, padj)]
    return rows


def draw(comp, footnote, bold_rows=(), separator_after=None):
    rows = comp.drop_duplicates("row")[["row", "label", "note", "n"]].reset_index(drop=True)
    section_h = 0.98 + ROW_H * len(rows)
    height = 0.75 + 2 * section_h + 0.25
    fig = plt.figure(figsize=(10, height), facecolor="#ebebeb")
    fig.add_artist(Rectangle((0.015, 0.53 / height), 0.97, 1 - 0.65 / height, transform=fig.transFigure,
                             facecolor="white", edgecolor="black", linewidth=2.4, zorder=-1))
    top = 0.12
    for var, spec in (("family", FAMILY), ("structure", STRUCTURE)):
        data = comp[comp.variable == var]
        shown = [lv for lv in spec["levels"] if data.loc[data.level == lv, "loci"].sum() > 0]
        fig.text(0.045, 1 - (top + 0.36) / height, spec["title"], fontsize=16, weight="bold")
        handles = [Line2D([], [], linestyle="none", marker=m, markersize=13, color=f)
                   for lv, m, f in zip(spec["levels"], spec["markers"], spec["fills"]) if lv in shown]
        fig.legend(handles, shown, loc="upper left", bbox_to_anchor=(0.038, 1 - (top + 0.44) / height),
                   ncol=4, frameon=False, fontsize=11, handlelength=1.3, handletextpad=0.55, columnspacing=1.4)
        ax = fig.add_axes((0.39, 1 - (top + section_h) / height, 0.56, ROW_H * len(rows) / height))
        ax.set(xlim=(0, 100), ylim=(len(rows) - 0.5, -0.5))
        ax.axis("off")
        for y, r in rows.iterrows():
            weight = "bold" if r.row in bold_rows else "normal"
            ax.text(-61.6, y + 0.07, r.label, va="bottom", fontsize=11, weight=weight, clip_on=False)
            ax.text(-61.6, y + 0.12, f"n = {r.n:,}{r.note}", va="top", fontsize=10, color="#595955", clip_on=False)
            left = 0
            group = data[data.row == r.row].set_index("level").percent.reindex(spec["levels"])
            for share, fill, ink in zip(group, spec["fills"], spec["inks"]):
                ax.barh(y, share, left=left, height=0.66, color=fill, edgecolor="white", linewidth=0.9)
                if share >= 5:
                    ax.text(left + share / 2, y, f"{share:.0f}%", color=ink, ha="center", va="center",
                            fontsize=11, weight="bold")
                left += share
            if separator_after == r.row:
                ax.plot([-61.6, 100], [y + 0.5, y + 0.5], color="#c2c2c2", linewidth=0.8, clip_on=False)
        top += section_h + 0.25
    fig.text(0.025, 0.2 / height, footnote, fontsize=9, style="italic", va="center")
    return fig


def save(fig, name):
    fig.savefig(FIGURES / f"{name}.pdf")
    fig.savefig(FIGURES / f"{name}.png", dpi=300)
    plt.close(fig)


def main():
    ann = read_annotation()
    assoc_table = pd.read_csv(TABLES / "05_cancer_type_associated_loci.tsv", sep="\t")
    hc_table = pd.read_csv(TABLES / "04_high_confidence_loci.tsv", sep="\t")
    funnel = pd.read_csv(TABLES / "00_filter_funnel.tsv", sep="\t").set_index("step").n_loci
    samples = pd.read_csv(TABLES / "02_cancer_type_counts.tsv", sep="\t")

    annotated = ann.index
    tested = pd.Index(hc_table.locus[hc_table.high_confidence])
    assoc = assoc_table[assoc_table.cancer_type_associated]
    associated = pd.Index(assoc.locus)
    for name, loci, expected in (("high-confidence", tested, funnel["high_confidence"]),
                                 ("associated", associated, funnel["cancer_type_associated"])):
        if len(loci) != expected or loci.has_duplicates or not loci.isin(annotated).all():
            raise ValueError(f"{name} loci do not match the funnel or the GTF")
    if not associated.isin(tested).all():
        raise ValueError("Associated loci are not a subset of high-confidence loci")

    cols = ["row", "label", "note", "variable", "level", "loci", "n", "percent"]
    main_rows = (composition(ann, annotated, "annotated", "All annotated", "")
                 + composition(ann, tested, "tested", "High-confidence", " tested")
                 + composition(ann, associated, "associated", "Cancer-type-associated", ""))
    main_comp = pd.DataFrame(main_rows, columns=cols)
    n_samples = int(pd.read_csv(TABLES / "00_filter_funnel.tsv", sep="\t").n_samples.iloc[0])
    run = OUT_ROOT.replace("TARGET_Analysis", "").strip("_").replace("_", ", ") or "full cohort"
    save(draw(main_comp, f"Telescope hg38 HERV annotation; {n_samples:,} TARGET samples ({run}). "
                         "Categories under 5% are unlabelled.",
              bold_rows={"associated"}),
         "Fig7_HERV_family_and_structure")

    type_rows = composition(ann, annotated, "annotated", "All annotated", "")
    present = [t for t in TYPE_ORDER if t in set(assoc.top_cancer_type)]
    extra = sorted(set(assoc.top_cancer_type) - set(TYPE_ORDER))
    for t in present + extra:
        loci = pd.Index(assoc.locus[assoc.top_cancer_type == t])
        type_rows += composition(ann, loci, t, f"{t}, {TYPE_NAME.get(t, t)}", " associated loci")
    type_comp = pd.DataFrame(type_rows, columns=cols)
    save(draw(type_comp, "Cancer-type-associated HERV loci, assigned to the cancer type with the highest mean. "
                         "Categories under 5% are unlabelled.", separator_after="annotated"),
         "Fig7b_HERV_family_and_structure_by_cancer_type")

    pd.concat([main_comp.assign(figure="Fig7"), type_comp[type_comp.row != "annotated"].assign(figure="Fig7b")]) \
        .drop(columns="note").to_csv(TABLES / "Fig7_composition.tsv", sep="\t", index=False)
    fisher = pd.DataFrame(
        enrichment(ann, associated, annotated, "cancer_type_associated", "all_annotated")
        + enrichment(ann, associated, tested, "cancer_type_associated", "high_confidence_tested")
        + enrichment(ann, tested, annotated, "high_confidence_tested", "all_annotated"),
        columns=["target", "background", "variable", "level", "target_with", "target_without",
                 "rest_with", "rest_without", "odds_ratio", "pvalue", "padj_bh"])
    fisher.to_csv(TABLES / "Fig7_enrichment_fisher.tsv", sep="\t", index=False)
    out = ann.assign(high_confidence=ann.index.isin(tested), cancer_type_associated=ann.index.isin(associated))
    out["top_cancer_type"] = assoc.set_index("locus").top_cancer_type.reindex(out.index)
    out.to_csv(TABLES / "Fig7_locus_annotation.tsv", sep="\t")

    pd.set_option("display.width", 200)
    print(main_comp.pivot(index=["row", "n"], columns="level", values="percent").round(1))
    print(type_comp.pivot(index=["row", "n"], columns="level", values="percent").round(1))
    print(fisher[fisher.level.isin(["ERV1", "ERVL", "ERVK", "prototype", "oneside", "internal"])].to_string(index=False))
    print(samples.to_string(index=False))


if __name__ == "__main__":
    main()
