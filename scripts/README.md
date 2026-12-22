# Analysis scripts: locus-level HERV and LINE-1 expression in the TARGET cohort

These scripts take the merged Telescope count matrices and produce every analysis table, figure and number
in the manuscript. All eligible samples are analyzed (3,155 tumors at diagnosis); no sample is subsampled.
The analysis is run twice: on the full cohort, and on stranded libraries only (2,847 samples) as a check on
library preparation.

Read processing and Telescope quantification are in the processing pipeline repository
(https://github.com/fengsh27/telescope-profiling-pipeline).

## Scripts

| Script | What it does | Output |
|---|---|---|
| `01_pipeline.R` | Sample selection, TPM, expression filter, TMM logCPM, high-confidence filter, UMAP, neighbor purity, Kruskal–Wallis test and Cohen's *d* per cancer type | `tables/00`–`09`, `00_pipeline_summary.txt` |
| `02_figures.R` | Genome map, sample donut, filtering workflow, UMAP by cancer type and by library strandedness, associated loci per cancer type | `figures/Fig2`–`Fig6` |
| `03_fig7_herv_structure.py` | Family class and proviral structure of HERV locus sets, Fisher's exact tests | `figures/Fig7*_HERV_*`, `tables/Fig7_*` |
| `04_fig7_line_classes.py` | L1Base class of LINE-1 locus sets, Fisher's exact tests | `figures/Fig7*_LINE_*`, `tables/Fig7_LINE_*` |
| `05_manuscript_statistics.py` | Numbers quoted in the text that are not in the pipeline tables (mapped fragments, filter shares, agreement between the two analyses, neighbors of unstranded samples) | `TARGET_Analysis/manuscript_statistics.tsv` |
| `06_compose_figures.py` | Assembles the multi-panel manuscript figures | `manuscript_figures/Figure1`–`Figure7` |
| `run_full_cohort.sbatch` | Slurm array job: `01` and `02` for both classes and both analyses | |

Manuscript Figures 1–4 are `Figure1`–`Figure4`; Supplementary Figures 1–3 are `Figure5`–`Figure7`.

## Input

The project folder (the working directory, or the environment variable `TARGET_TE_BASE`) must contain:

| Path | Content |
|---|---|
| `merged/TARGET_herv_counts.tsv.gz`, `merged/TARGET_line_counts.tsv.gz` | Raw Telescope counts, loci × 4,374 files |
| `merged/TARGET_herv_loci.tsv`, `merged/TARGET_line_loci.tsv` | Family, position and strand of each locus |
| `merged/TARGET_sample_metadata_extended.tsv` | Sample table, one row per file |
| `meta-data/gdc_sample_sheet.2026-09-28.tsv` | GDC sample sheet (project of each file) |
| `annotation/HG38_HERV_all_families_telescope_ann.gtf` | Telescope HERV annotation with family and structure category |
| `annotation/TE_HERV_L1.hg38.nochr.gtf` | Combined HERV and L1Base annotation used for quantification |

## How to run

```bash
cd <project folder>

# 01 and 02, both classes, full cohort and stranded-only (about one minute and 3 GB per task)
sbatch --account=<account> scripts/run_full_cohort.sbatch

# or one at a time: class, output folder, stranded only (0/1)
Rscript scripts/01_pipeline.R HERV TARGET_Analysis 0
Rscript scripts/02_figures.R  HERV TARGET_Analysis 0
Rscript scripts/01_pipeline.R HERV TARGET_Analysis_stranded 1
Rscript scripts/02_figures.R  HERV TARGET_Analysis_stranded 1
# ... and the same four lines with LINE

# after both classes and both analyses have finished
python scripts/03_fig7_herv_structure.py TARGET_Analysis
python scripts/04_fig7_line_classes.py  TARGET_Analysis
python scripts/05_manuscript_statistics.py TARGET_Analysis TARGET_Analysis_stranded
python scripts/06_compose_figures.py
```

Results are written to `<output folder>/<HERV|LINE>/Output/{tables,figures}`. Random seeds are fixed (1234), so a
rerun gives the same tables.

## Software

R 4.4.0 with edgeR 4.4.2, uwot 0.2.4, matrixStats 1.5.0, data.table 1.18.2.1, ggplot2 4.0.2, ggrepel, scales and
circlize 0.4.18. Python 3.13 with pandas 2.3.2, NumPy, SciPy 1.16.0, statsmodels 0.14.5, Matplotlib 3.10.3 and Pillow.
