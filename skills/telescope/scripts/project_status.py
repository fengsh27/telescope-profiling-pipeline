#!/usr/bin/env python3
"""Progress and health of a project, as totals and manifest numbers only.

    python project_status.py --config cfg
    python project_status.py --config cfg --ids 0-19

A sample is finished when its counts file exists. The health check compares the
fragments Telescope processed with the read pairs bowtie2 reported: they must
be equal. Many more fragments than pairs means a coordinate-sorted BAM got
through. Reads one line of each run-statistics file and bowtie2 log; never
prints sample names. Python 3.6 compatible.
"""

import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import (add_config_arg, load_config, parse_ids, existing_manifest_ids,  # noqa: E402
                     manifest_path, read_manifest_rows)
from submit import bowtie2_pairs, counts_done  # noqa: E402


def fragments(cfg, sample):
    p = os.path.join(cfg["project"], "output", "TELESCOPE", sample, f"{sample}-run_stats.tsv")
    try:
        with open(p) as f:
            m = re.search(r"\ttotal_fragments:(\d+)", f.readline())
    except OSError:
        return None
    return int(m.group(1)) if m else None


def id_ranges(ids):
    out, ids = [], sorted(ids)
    for i in ids:
        if out and i == out[-1][1] + 1:
            out[-1][1] = i
        else:
            out.append([i, i])
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in out) or "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    add_config_arg(ap)
    ap.add_argument("--ids", help="manifest ids, e.g. 0-19 (default: all)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    ids = parse_ids(args.ids) if args.ids else existing_manifest_ids(cfg)
    if not ids:
        sys.exit("no manifests yet")

    state = {"finished": [], "part finished": [], "aligned, waiting for step 2": [], "not aligned yet": []}
    total = done = checked = 0
    off, unchecked = [], []
    for i in ids:
        if not os.path.isfile(manifest_path(cfg, i)):
            sys.exit(f"no manifest_{i}.tsv")
        samples = [r["sample"] for r in read_manifest_rows(manifest_path(cfg, i))]
        fin = [s for s in samples if counts_done(cfg, s)]
        total, done = total + len(samples), done + len(fin)
        tmp = os.path.join(cfg["project"], f"tmp_{i}")
        left = [s for s in samples if s not in fin]
        if not left:
            state["finished"].append(i)
        elif fin:
            state["part finished"].append(i)
        elif all(os.path.isfile(os.path.join(tmp, f"{s}.stranded_mode")) for s in left):
            state["aligned, waiting for step 2"].append(i)
        else:
            state["not aligned yet"].append(i)
        for s in fin:
            frag, pairs = fragments(cfg, s), bowtie2_pairs(cfg, s)
            if frag is None or pairs is None:
                unchecked.append(i)
                continue
            checked += 1
            if frag != pairs:
                off.append(i)

    print(f"samples finished : {done} of {total}")
    for k, v in state.items():
        print(f"manifests {k:<28}: {len(v):>4}  ({id_ranges(v)})")
    print(f"health check     : {checked} checked, {len(off)} with fragments != read pairs"
          + (f" (manifests {id_ranges(set(off))})" if off else ""))
    if unchecked:
        print(f"could not check  : {len(unchecked)} (missing log or statistics; manifests {id_ranges(set(unchecked))})")
    return 1 if off else 0


if __name__ == "__main__":
    sys.exit(main())
