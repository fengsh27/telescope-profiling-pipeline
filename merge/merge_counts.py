#!/usr/bin/env python3
"""Merge per-sample Telescope counts into one HERV and one LINE-1 matrix.

Reads <project>/output/TELESCOPE/<sample>/<sample>-TE_counts.tsv (and the
run_stats / telescope_summary files next to it) for every sample of every
project directory given, and writes to --out:

  TARGET_herv_counts.tsv.gz, TARGET_line_counts.tsv.gz
      loci (rows) x samples (columns), integer counts; a locus missing from a
      sample's file is 0; '__no_feature' is left out
  TARGET_herv_loci.tsv, TARGET_line_loci.tsv
      class, family, chrom, start, end, strand, n_exons per locus (from the GTF)
  merged_samples.tsv
      one row per sample: Telescope mode, strandedness call, run statistics,
      __no_feature count and HERV / LINE-1 totals, plus the columns of
      --sample-info if given (except its 'path' column)

The prefix 'TARGET' can be changed with --prefix. HERV and LINE-1 are told
apart by the GTF source column (rmsk = HERV, l1base = LINE), as in the
Telescope HERV + L1 annotation.

  python merge/merge_counts.py --annotation ann.gtf --out merged/ \\
      [--sample-info bam_table.tsv] PROJECT_DIR [PROJECT_DIR ...]

Python 3.6 compatible; needs pandas and numpy.
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

RUN_STATS = ["total_fragments", "pair_mapped", "pair_mixed", "unmapped",
             "unique", "ambig", "overlap_unique", "overlap_ambig"]
SOURCES = {"rmsk": "HERV", "l1base": "LINE"}


def die(msg):
    sys.exit("merge_counts: " + msg)


def gtf_loci(path):
    """One row per locus from the exon lines: span, strand, number of exons, class."""
    rows = {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = re.search(r'gene_id "([^"]*)"', f[8])
            if not m:
                die("exon line without gene_id in " + path)
            g, st, en = m.group(1), int(f[3]), int(f[4])
            r = rows.get(g)
            if r is None:
                cls = SOURCES.get(f[1])
                if cls is None:
                    die("unknown annotation source %r (expected %s)" % (f[1], ", ".join(SOURCES)))
                rows[g] = {"class": cls, "chrom": f[0], "start": st, "end": en,
                           "strand": f[6], "n_exons": 1}
            else:
                if r["chrom"] != f[0]:
                    die("locus on two chromosomes: " + g)
                r["start"] = min(r["start"], st)
                r["end"] = max(r["end"], en)
                r["n_exons"] += 1
    if not rows:
        die("no exon lines in " + path)
    ann = pd.DataFrame.from_dict(rows, orient="index")
    ann["family"] = [i.rsplit("_", 1)[0] if "_" in i else i for i in ann.index]
    return ann


def read_strandedness(project):
    """qc/strandedness.tsv of a project, indexed by sample (empty if absent)."""
    p = os.path.join(project, "qc", "strandedness.tsv")
    if not os.path.exists(p):
        return pd.DataFrame()
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).set_index("sample")


def samples_of(project):
    d = os.path.join(project, "output", "TELESCOPE")
    if not os.path.isdir(d):
        die("no output/TELESCOPE in " + project)
    out = []
    for s in sorted(os.listdir(d)):
        if os.path.isdir(os.path.join(d, s)):
            if not os.path.exists(os.path.join(d, s, s + "-TE_counts.tsv")):
                die("missing counts for sample %s in %s" % (s, project))
            out.append(s)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("projects", nargs="+", help="pipeline project directories")
    ap.add_argument("--annotation", required=True, help="Telescope GTF used for quantification")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--prefix", default="TARGET", help="file name prefix (default TARGET)")
    ap.add_argument("--sample-info", help="TSV with a column 'id' (sample); its other columns are added")
    ap.add_argument("--drop-info-cols", default="path",
                    help="comma-separated --sample-info columns not to copy (default: path, which holds local paths)")
    a = ap.parse_args()

    ann = gtf_loci(a.annotation)
    print("annotation: %d loci %s" % (len(ann), ann["class"].value_counts().to_dict()), flush=True)

    cols, meta = {}, []
    for project in a.projects:
        qc = read_strandedness(project)
        for s in samples_of(project):
            if s in cols:
                die("sample %s appears in more than one project" % s)
            td = os.path.join(project, "output", "TELESCOPE", s)
            c = pd.read_csv(os.path.join(td, s + "-TE_counts.tsv"), sep="\t", index_col=0)["count"]
            if c.index.duplicated().any():
                die("duplicate loci for sample " + s)
            cols[s] = c
            with open(os.path.join(td, s + "-run_stats.tsv")) as fh:
                rs = dict(re.findall(r"(\w+):(\d+)", fh.readline()))
            sm = pd.read_csv(os.path.join(td, s + "_telescope_summary.tsv"), sep="\t",
                             dtype=str, keep_default_na=False).iloc[0]
            q = qc.loc[s] if s in qc.index else {}
            row = {"file_id": s, "telescope_mode": sm["stranded_mode"],
                   "strand_call": q.get("stranded_mode", ""),
                   "strand_frac_rf": q.get("frac_rf", ""), "strand_frac_fr": q.get("frac_fr", ""),
                   "centers": q.get("centers", ""), "n_libraries": q.get("n_libraries", "")}
            for k in RUN_STATS:
                if k not in rs:
                    die("%s missing from run_stats of %s" % (k, s))
                row[k] = int(rs[k])
            meta.append(row)
        print("read %s: %d samples so far" % (os.path.basename(os.path.normpath(project)), len(cols)), flush=True)

    mat = pd.DataFrame(cols).fillna(0)
    if not (mat.values == np.round(mat.values)).all():
        die("non-integer counts found")
    mat = mat.astype(np.int64)
    nf = mat.loc["__no_feature"] if "__no_feature" in mat.index else None
    mat = mat.loc[mat.index != "__no_feature"]
    unknown = [i for i in mat.index if i not in ann.index]
    if unknown:
        die("%d loci not in the annotation, e.g. %s" % (len(unknown), unknown[:5]))

    m = pd.DataFrame(meta).set_index("file_id").loc[mat.columns]
    m["mapped_fragments"] = m["total_fragments"] - m["unmapped"]
    m["mapped_frac"] = m["mapped_fragments"] / m["total_fragments"]
    m["no_feature_count"] = nf.reindex(m.index).values if nf is not None else 0

    os.makedirs(a.out, exist_ok=True)
    lc = ann.loc[mat.index, "class"]
    for cls, name in (("HERV", "herv"), ("LINE", "line")):
        sub = mat.loc[lc == cls].sort_index()
        sub.index.name = "locus"
        m[name + "_total_count"] = sub.sum(axis=0).reindex(m.index).values
        sub.to_csv(os.path.join(a.out, "%s_%s_counts.tsv.gz" % (a.prefix, name)), sep="\t", compression="gzip")
        loci = ann.loc[sub.index, ["class", "family", "chrom", "start", "end", "strand", "n_exons"]]
        loci.index.name = "locus"
        loci.to_csv(os.path.join(a.out, "%s_%s_loci.tsv" % (a.prefix, name)), sep="\t")
        print("%s: %d loci x %d samples" % (cls, sub.shape[0], sub.shape[1]), flush=True)

    if a.sample_info:
        info = pd.read_csv(a.sample_info, sep="\t", dtype=str, keep_default_na=False)
        if "id" not in info.columns or info["id"].duplicated().any():
            die("--sample-info needs a unique column 'id'")
        info = info.set_index("id").drop(columns=[c for c in a.drop_info_cols.split(",") if c], errors="ignore")
        missing = [s for s in m.index if s not in info.index]
        if missing:
            die("%d samples not in --sample-info, e.g. %s" % (len(missing), missing[:3]))
        m = info.loc[m.index].join(m)
    m.index.name = "file_id"
    m.to_csv(os.path.join(a.out, "merged_samples.tsv"), sep="\t")
    print("merged_samples.tsv: %d samples; %d annotated loci with no count in any sample are not in the matrices"
          % (len(m), len(ann) - len(mat)), flush=True)


if __name__ == "__main__":
    main()
