# Merging per-sample counts

These scripts turn the per-sample Telescope outputs of one or more pipeline
projects into cohort-wide count matrices and a sample table. They read only
files that the pipeline wrote; they do not touch BAM or FASTQ files.

| Script | What it does | Writes |
|---|---|---|
| `merge_counts.py` | Joins `output/TELESCOPE/<sample>/<sample>-TE_counts.tsv` of every sample, fills loci missing from a sample with 0, leaves out `__no_feature`, splits HERV from LINE-1 by the GTF source column (`rmsk` / `l1base`) | `<prefix>_herv_counts.tsv.gz`, `<prefix>_line_counts.tsv.gz`, `<prefix>_herv_loci.tsv`, `<prefix>_line_loci.tsv`, `merged_samples.tsv` |
| `target_sample_table.py` | TARGET only: adds QC metrics and flags, duplicate-barcode handling (`selected_for_analysis`) and file metadata from the open GDC API (sample type, library selection, read length) | `TARGET_sample_metadata.tsv` |

`merged_samples.tsv` has, per sample, the Telescope mode, the strandedness call
(from `qc/strandedness.tsv`), the Telescope run statistics, mapped fragments,
the `__no_feature` count and the HERV and LINE-1 totals, plus the columns of
`--sample-info` (its `path` column is dropped, as it holds local paths).

## Usage

```bash
# 1. Merge. List the project directories in the order the columns should have.
python merge/merge_counts.py \
    --annotation <ref_dir>/HG38_HERV_LINE_all_families_telescope_ann.gtf \
    --out merged/ \
    --sample-info bam_table.tsv \
    <project_1> <project_2> ...

# 2. TARGET: build the sample table (needs internet access to api.gdc.cancer.gov)
python merge/target_sample_table.py --merged merged/ --gdc-json merged/gdc_files.json
```

For TARGET, `bam_table.tsv` is the BAM table made from the GDC sample sheet
(columns `id`, `filename`, `size`, `project`, `case_id`, `sample_id`,
`tissue_type`, `tumor_descriptor`, `specimen_type`); combine the tables of all
projects into one file first. `--gdc-json` stores the GDC answer; when the file
exists it is read instead of querying again, so later runs give the same table
even if GDC metadata change. Only file-level metadata are requested from the
GDC (an open endpoint); no controlled data are sent.

Both scripts run in the pipeline's conda environment (Python 3.6, pandas) and
in newer Python versions. Merging the 4,374 TARGET samples was run as a batch job with 32 GB of memory;
use a batch job rather than a login node for cohorts of this size.

## Definitions in the TARGET sample table

- `mapped_fragments` = `total_fragments - unmapped`; `mapped_frac` = its share of `total_fragments`.
- `herv_cpm_total`, `line_cpm_total`: matrix column sum per million mapped fragments.
- `herv_cpm_total_z`, `line_cpm_total_z`: robust z-score (median, MAD x 1.4826) of log2(CPM + 1) within project and Telescope mode.
- `qc_flags`: `low_depth` (< 5 million mapped fragments), `low_mapping` (< 50% mapped), `herv_outlier`, `line_outlier` (|z| > 5).
- `qc_pass`: `no` if `low_depth` or `low_mapping`.
- `selected_for_analysis`: one file per sample barcode, choosing a QC-passing file first, then a stranded one, then the one with most mapped fragments; `no` for QC failures.
- `sample_group`: diagnosis, relapse, normal, post_treatment, metastatic or model (cell lines and cancer models), from the GDC sample type.
- `site`: BM (bone marrow), PB (peripheral blood) or other; `standard_barcode`: barcode has the form `TARGET-NN-XXXXXX-NNX`.
