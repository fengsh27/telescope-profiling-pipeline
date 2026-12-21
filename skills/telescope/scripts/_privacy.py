"""Keep sample-level information out of an AI assistant's view.

The pipeline scripts process sequencing data on the cluster; the assistant that
drives them must not see it. Whatever a script prints goes into the assistant's
context, so when these scripts run under Claude Code (which sets CLAUDECODE in
its shells) everything written to stdout/stderr is filtered:

    sample and input-file names  -> [sample]
    sequence-like strings (20+)  -> [sequence]
    read names (a:b:c:d:e...)    -> [read]

Files the scripts write are complete; only what is printed is filtered.

    TELESCOPE_HIDE_SAMPLES=1    filter for any caller
    TELESCOPE_HIDE_SAMPLES=0    never filter (a person working by hand)

This limits accidental disclosure. It is not a security boundary: it cannot
stop a program that opens the data files itself. Python 3.6 compatible.
"""

import csv
import os
import re
import sys

MIN_NAME = 4      # shorter names would also match ordinary words and counts
SEQUENCE = re.compile(r"(?<![A-Za-z0-9])[ACGTNacgtn]{20,}(?![A-Za-z0-9])")
READ_NAME = re.compile(r"@?[\w.\-]+(?::[\w.\-+]+){4,}")
INPUT_SUFFIX = re.compile(r"\.(bam|cram|sam|f(ast)?q)(\.gz)?$")


def hidden():
    v = os.environ.get("TELESCOPE_HIDE_SAMPLES", "").strip().lower()
    if v:
        return v not in ("0", "no", "false")
    return bool(os.environ.get("CLAUDECODE"))


def _first_column(path):
    try:
        with open(path) as f:
            return [ln.split("\t", 1)[0].strip() for ln in f]
    except OSError:
        return []


def _input_name(path):
    return INPUT_SUFFIX.sub("", os.path.basename(path))


def sample_names(cfg):
    """Every sample or input-file name this project knows about."""
    names = set()
    project = cfg["project"]
    mdir = os.path.join(project, "manifests")
    if os.path.isdir(mdir):
        for fn in os.listdir(mdir):
            if fn.startswith("manifest_") and fn.endswith(".tsv"):
                names.update(_first_column(os.path.join(mdir, fn)))
    for fn in ("strandedness.tsv", "strandedness_overrides.tsv"):
        names.update(_first_column(os.path.join(project, "qc", fn)))
    if cfg.get("bam_table") and os.path.isfile(cfg["bam_table"]):
        with open(cfg["bam_table"], newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                names.add((r.get(cfg["bam_sample_col"]) or "").strip())
                names.add(_input_name((r.get(cfg["bam_path_col"]) or "").strip()))
    sdir = cfg.get("samples_dir")
    if cfg["input_type"] == "fastq" and sdir and os.path.isdir(sdir):
        for fn in os.listdir(sdir):
            for suffix in (cfg["fastq_suffix_1"], cfg["fastq_suffix_2"]):
                if fn.endswith(suffix):
                    names.add(fn[:-len(suffix)])
    return {n for n in names if len(n) >= MIN_NAME and n != "sample"}


def make_filter(names):
    rx = None
    if names:
        alt = "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
        rx = re.compile(r"(?<![A-Za-z0-9])(?:" + alt + r")(?![A-Za-z0-9])")

    def clean(text):
        if rx:
            text = rx.sub("[sample]", text)
        return READ_NAME.sub("[read]", SEQUENCE.sub("[sequence]", text))
    return clean


class _Filtered(object):
    def __init__(self, stream, clean):
        self._stream, self._clean = stream, clean

    def write(self, text):
        self._stream.write(self._clean(text))
        return len(text)

    def writelines(self, lines):
        for ln in lines:
            self.write(ln)

    def __getattr__(self, name):
        return getattr(self._stream, name)


def install(cfg):
    """Filter this process's stdout and stderr if sample names must be hidden."""
    if not hidden() or isinstance(sys.stdout, _Filtered):
        return
    clean = make_filter(sample_names(cfg))
    sys.stdout, sys.stderr = _Filtered(sys.stdout, clean), _Filtered(sys.stderr, clean)
