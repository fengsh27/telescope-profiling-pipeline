#!/usr/bin/env python3
"""Build the TARGET sample table deposited with the merged matrices.

Starts from merge_counts.py output (run with --sample-info pointing to the
GDC BAM table: id, filename, size, project, case_id, sample_id, tissue_type,
tumor_descriptor, specimen_type) and adds:

  QC        herv/line CPM totals, loci detected, robust z-scores, qc_flags,
            qc_pass (low_depth: < 5 million mapped fragments; low_mapping:
            < 50% of fragments mapped; outliers: |z| > 5 within project and
            Telescope mode; only low_depth and low_mapping fail a sample)
  barcodes  n_bams_for_barcode, duplicate_barcode, barcode_modes and
            selected_for_analysis (one file per sample barcode: QC pass first,
            then stranded, then the most mapped fragments)
  GDC       sample_type, library_selection and read_length from the open GDC
            API (files endpoint), plus sample_group, site, standard_barcode

  python merge/target_sample_table.py --merged merged/ [--gdc-json gdc_files.json]

Writes <merged>/TARGET_sample_metadata.tsv, rows in matrix column order. Only
file-level metadata is requested from the GDC; no controlled data are sent.
--gdc-json keeps the API response so that a rerun gives the same table (GDC
metadata can change between data releases).
"""
import argparse
import json
import os
import sys
import urllib.request

import numpy as np
import pandas as pd

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_QUERY = {
    "filters": {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.program.name", "value": ["TARGET"]}},
        {"op": "in", "content": {"field": "data_format", "value": ["BAM"]}},
        {"op": "in", "content": {"field": "experimental_strategy", "value": ["RNA-Seq"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR 2-Pass Genome"]}}]},
    "fields": "file_id,cases.samples.submitter_id,cases.samples.sample_type,"
              "analysis.metadata.read_groups.library_selection,analysis.metadata.read_groups.read_length",
    "size": "10000", "format": "JSON"}

COLUMNS = [
    "file_id", "project", "case_id", "sample_barcode", "tissue_type", "tumor_descriptor", "specimen_type",
    "telescope_mode", "strand_call", "strand_frac_rf", "strand_frac_fr", "centers", "n_libraries",
    "bam_filename", "bam_size_bytes", "total_fragments", "pair_mapped", "unique", "ambig",
    "overlap_unique", "overlap_ambig", "n_bams_for_barcode", "duplicate_barcode", "barcode_modes",
    "no_feature_count", "herv_total_count", "line_total_count", "unmapped", "pair_mixed",
    "mapped_fragments", "mapped_frac", "herv_cpm_total", "line_cpm_total", "herv_loci_detected",
    "line_loci_detected", "herv_cpm_total_z", "line_cpm_total_z", "qc_flags", "qc_pass",
    "selected_for_analysis", "sample_type", "library_selection", "read_length", "sample_group", "site",
    "standard_barcode"]


def die(msg):
    sys.exit("target_sample_table: " + msg)


def gdc_files(cache):
    if cache and os.path.exists(cache):
        with open(cache) as fh:
            return json.load(fh)
    req = urllib.request.Request(GDC_FILES, data=json.dumps(GDC_QUERY).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        d = json.load(r)
    if cache:
        with open(cache, "w") as fh:
            json.dump(d, fh)
    return d


def gdc_table(d):
    rows = {}
    join = lambda rg, k: "|".join(sorted({str(x.get(k)) for x in rg}))
    for h in d["data"]["hits"]:
        rg = h["analysis"]["metadata"]["read_groups"]
        samples = [s for c in h.get("cases", []) for s in c.get("samples", [])]
        if len(samples) != 1:
            die("file %s has %d samples" % (h["file_id"], len(samples)))
        rows[h["file_id"]] = {"gdc_sample_barcode": samples[0]["submitter_id"],
                              "sample_type": samples[0]["sample_type"],
                              "library_selection": join(rg, "library_selection"),
                              "read_length": join(rg, "read_length")}
    return pd.DataFrame.from_dict(rows, orient="index")


def robust_z(x):
    med = x.median()
    mad = (x - med).abs().median() * 1.4826
    return (x - med) / mad if mad > 0 else x * 0.0


def sample_group(t):
    if t in ("Cell Lines", "Next Generation Cancer Model"):
        return "model"
    if "Post-treatment" in t:
        return "post_treatment"
    if "Normal" in t:
        return "normal"
    if "Recurrent" in t:
        return "relapse"
    if t == "Metastatic":
        return "metastatic"
    if not t.startswith("Primary"):
        die("unexpected sample type " + t)
    return "diagnosis"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--merged", required=True, help="merge_counts.py output directory")
    ap.add_argument("--gdc-json", help="cache of the GDC API response (read if present, else written)")
    a = ap.parse_args()

    m = pd.read_csv(os.path.join(a.merged, "merged_samples.tsv"), sep="\t", dtype=str,
                    keep_default_na=False).set_index("file_id")
    need = ["project", "case_id", "sample_id", "tissue_type", "tumor_descriptor", "specimen_type",
            "filename", "size"]
    if [c for c in need if c not in m.columns]:
        die("merged_samples.tsv lacks %s; run merge_counts.py with --sample-info <GDC BAM table>"
            % [c for c in need if c not in m.columns])
    m = m.rename(columns={"sample_id": "sample_barcode", "filename": "bam_filename", "size": "bam_size_bytes"})
    num = ["total_fragments", "unmapped", "mapped_fragments", "herv_total_count", "line_total_count"]
    for c in num:
        m[c] = pd.to_numeric(m[c])
    m["mapped_frac"] = pd.to_numeric(m["mapped_frac"])

    # barcodes with more than one BAM
    n = m.groupby("sample_barcode")["project"].transform("size")
    m["n_bams_for_barcode"] = n
    m["duplicate_barcode"] = np.where(n > 1, "yes", "no")
    m["barcode_modes"] = m.groupby("sample_barcode")["telescope_mode"].transform(lambda x: ",".join(sorted(set(x))))

    # QC
    for cls in ("herv", "line"):
        cnt = pd.read_csv(os.path.join(a.merged, "TARGET_%s_counts.tsv.gz" % cls), sep="\t", index_col=0)
        if list(cnt.columns) != list(m.index):
            die("columns of the %s matrix differ from merged_samples.tsv" % cls)
        m[cls + "_cpm_total"] = m[cls + "_total_count"] / m["mapped_fragments"] * 1e6
        m[cls + "_loci_detected"] = (cnt > 0).sum(axis=0)
    grp = m["project"] + "|" + m["telescope_mode"]
    for cls in ("herv", "line"):
        m[cls + "_cpm_total_z"] = np.log2(m[cls + "_cpm_total"] + 1).groupby(grp).transform(robust_z)
    flags = pd.DataFrame(index=m.index)
    flags["low_depth"] = m["mapped_fragments"] < 5e6
    flags["low_mapping"] = m["mapped_frac"] < 0.5
    flags["herv_outlier"] = m["herv_cpm_total_z"].abs() > 5
    flags["line_outlier"] = m["line_cpm_total_z"].abs() > 5
    m["qc_flags"] = [",".join(c for c in flags.columns if flags.loc[i, c]) for i in flags.index]
    m["qc_pass"] = np.where(flags[["low_depth", "low_mapping"]].any(axis=1), "no", "yes")

    # one file per sample barcode
    order = m.assign(_ok=(m["qc_pass"] == "yes").astype(int), _rf=(m["telescope_mode"] == "RF").astype(int)) \
             .sort_values(["_ok", "_rf", "mapped_fragments"], ascending=False)
    keep = order.groupby("sample_barcode").head(1).index
    m["selected_for_analysis"] = np.where(m.index.isin(keep) & (m["qc_pass"] == "yes"), "yes", "no")

    # GDC file metadata
    g = gdc_table(gdc_files(a.gdc_json))
    missing = [s for s in m.index if s not in g.index]
    if missing:
        die("%d files not returned by the GDC, e.g. %s" % (len(missing), missing[:3]))
    g = g.loc[m.index]
    if (g["gdc_sample_barcode"] != m["sample_barcode"]).any():
        die("sample barcodes from the GDC differ from the BAM table")
    for c in ("sample_type", "library_selection", "read_length"):
        m[c] = g[c]
    m["sample_group"] = m["sample_type"].map(sample_group)
    m["site"] = np.where(m["sample_type"].str.contains("Peripheral|^Blood Derived Normal"), "PB",
                         np.where(m["sample_type"].str.contains("Marrow"), "BM", "other"))
    # sorted fractions and other special preparations have extra text in the barcode
    m["standard_barcode"] = m["sample_barcode"].str.match(r"^TARGET-\d\d-[A-Z0-9]+-\d\d[A-Z]$")

    m.index.name = "file_id"
    out = m.reset_index()[COLUMNS]
    out.to_csv(os.path.join(a.merged, "TARGET_sample_metadata.tsv"), sep="\t", index=False)
    print("TARGET_sample_metadata.tsv: %d files, %d QC failures, %d selected for analysis"
          % (len(out), (out["qc_pass"] == "no").sum(), (out["selected_for_analysis"] == "yes").sum()))


if __name__ == "__main__":
    main()
