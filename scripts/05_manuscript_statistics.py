"""Numbers quoted in the manuscript that the pipeline tables do not hold directly.

Usage: python 05_manuscript_statistics.py [full-cohort folder] [stranded-only folder]
       defaults: TARGET_Analysis TARGET_Analysis_stranded
Reads the tables written by 01_pipeline.R and writes <full-cohort folder>/manuscript_statistics.tsv:
  samples      mapped fragments of the analyzed samples; stranded and unstranded samples per cancer type (Table 1)
  filter       share of expressed loci removed by the high-confidence filter, and share of these with MAD = 0
  effect       median and interquartile range of Cohen's d of associated loci; top locus per cancer type
  stranded     loci assigned to the same cancer type in the full-cohort and stranded-only analyses
  library      share of the 15 nearest neighbors of unstranded AML and ALL samples that are also unstranded AML or ALL
"""
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

BASE = Path(os.environ.get("TARGET_TE_BASE", "."))
FULL = sys.argv[1] if len(sys.argv) > 1 else "TARGET_Analysis"
STRANDED = sys.argv[2] if len(sys.argv) > 2 else "TARGET_Analysis_stranded"
CLASSES = {"HERV": "HERV", "LINE": "LINE-1"}
KNN_K = 15
rows = []


def table(run, cls, name):
    return pd.read_csv(BASE / run / cls / "Output" / "tables" / name, sep="\t", low_memory=False)


def add(section, cls, statistic, value):
    rows.append((section, cls, statistic, value))


samples = table(FULL, "HERV", "01_samples_used.tsv")
add("samples", "", "analyzed samples", len(samples))
add("samples", "", "mapped fragments, median (million)", round(samples.mapped_fragments.median() / 1e6, 1))
add("samples", "", "mapped fragments, minimum (million)", round(samples.mapped_fragments.min() / 1e6, 1))
add("samples", "", "mapped fragments, maximum (million)", round(samples.mapped_fragments.max() / 1e6, 1))
add("samples", "", "share of fragments mapped, minimum (%)", round(100 * samples.mapped_frac.min(), 1))
stranded = samples.telescope_mode == "RF"
for cancer_type, group in samples.groupby("cancer_type"):
    is_rf = stranded[group.index]
    add("samples", "", f"{cancer_type}: stranded / unstranded", f"{int(is_rf.sum())} / {int((~is_rf).sum())}")
add("samples", "", "all: stranded / unstranded", f"{int(stranded.sum())} / {int((~stranded).sum())}")

for cls, label in CLASSES.items():
    for run in (FULL, STRANDED):
        hc = table(run, cls, "04_high_confidence_loci.tsv")
        removed = hc[~hc.high_confidence]
        add("filter", label, f"{run}: expressed loci removed by the high-confidence filter (%)",
            round(100 * len(removed) / len(hc), 1))
        add("filter", label, f"{run}: removed loci failing the outlier filter (%)",
            round(100 * (~removed.pass_outlier).mean(), 1))
        # TMM logCPM values of fragment-free samples agree only to floating-point precision.
        add("filter", label, f"{run}: removed loci with MAD = 0 (%)",
            round(100 * (removed.mad_logCPM_TMM < 1e-9).mean(), 1))

    assoc_all = table(FULL, cls, "05_cancer_type_associated_loci.tsv")
    add("effect", label, "high-confidence loci with Kruskal-Wallis BH < 0.05",
        f"{int((assoc_all.kruskal_fdr_bh < 0.05).sum())} of {len(assoc_all)}")
    assoc = assoc_all[assoc_all.cancer_type_associated]
    q1, q2, q3 = assoc.cohens_d.quantile([0.25, 0.5, 0.75])
    add("effect", label, "Cohen's d of associated loci, median (IQR)", f"{q2:.2f} ({q1:.2f}-{q3:.2f})")
    top = assoc.loc[assoc.groupby("top_cancer_type").cohens_d.idxmax()]
    for r in top.itertuples():
        add("effect", label, f"{r.top_cancer_type}: locus with the largest effect",
            f"{r.locus} {r.chrom}:{r.start:,}-{r.end:,}; mean {r.top_mean:.2f} vs {r.rest_mean:.2f}; d {r.cohens_d:.2f}")

    # Loci of the cancer types present in both analyses that keep their cancer type without unstranded libraries.
    str_assoc = table(STRANDED, cls, "05_cancer_type_associated_loci.tsv")
    str_top = str_assoc[str_assoc.cancer_type_associated].set_index("locus").top_cancer_type
    shared = assoc[assoc.top_cancer_type.isin(table(STRANDED, cls, "02_cancer_type_counts.tsv").cancer_type)]
    same = shared.locus.map(str_top) == shared.top_cancer_type
    add("stranded", label, "associated loci with the same cancer type in the stranded-only analysis",
        f"{int(same.sum())} of {len(shared)} ({100 * same.mean():.0f}%)")

    # Nearest neighbors by correlation distance on the scaled high-confidence profile, as in 01_pipeline.R.
    expr = pd.read_csv(BASE / FULL / cls / "Output" / "tables" / "08_TMM_logCPM_high_confidence_matrix.tsv.gz",
                       sep="\t", index_col=0)
    meta = samples.set_index("file_id").loc[expr.index]
    x = expr.to_numpy()
    x = (x - x.mean(0)) / x.std(0, ddof=1)
    x = x - x.mean(1, keepdims=True)
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    heme = meta.cancer_type.isin(["AML", "ALL"]).to_numpy()
    target = heme & (meta.telescope_mode != "RF").to_numpy()
    idx = np.where(target)[0]
    corr = x[idx] @ x.T
    corr[np.arange(len(idx)), idx] = -np.inf
    neighbors = np.argsort(-corr, axis=1)[:, :KNN_K]
    add("library", label, "unstranded AML and ALL samples", len(idx))
    add("library", label, f"their {KNN_K} nearest neighbors that are unstranded AML or ALL, mean (%)",
        round(100 * target[neighbors].mean(), 1))
    add("library", label, "expected by chance (%)", round(100 * (len(idx) - 1) / (len(meta) - 1), 1))

out = pd.DataFrame(rows, columns=["section", "class", "statistic", "value"])
out.to_csv(BASE / FULL / "manuscript_statistics.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 120, "display.max_rows", 200)
print(out.to_string(index=False))
