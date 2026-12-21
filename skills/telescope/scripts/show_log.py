#!/usr/bin/env python3
"""Show the end of a job's log without exposing sample names or reads.

    python show_log.py --config cfg --step 1 --id 12              # stderr of manifest 12's latest step-1 job
    python show_log.py --config cfg --step 2 --id 12 --stream out
    python show_log.py --config cfg --step 2 --id 12 --telescope  # Telescope's own error output, per failed sample
    python show_log.py --config cfg --step strandedness --id 3    # task 3 of the latest strandedness array
    python show_log.py --config cfg --step fastq --id 3           # task 3 of the latest FASTQ check array

An assistant must read logs through this script, never directly: commands and
tracebacks in the raw logs contain sample names and file paths. Run by a person
it prints the log unchanged. Reads only. Python 3.6 compatible.
"""

import argparse
import glob
import os
import sys
from collections import deque

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import add_config_arg, load_config, manifest_path, read_manifest_rows  # noqa: E402

ARRAYS = {"strandedness": "strand", "fastq": "fqchk"}


def tail(path, n):
    with open(path, errors="replace") as f:
        return "".join(deque(f, maxlen=n))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    add_config_arg(ap)
    ap.add_argument("--step", choices=["1", "2", "strandedness", "fastq"], required=True)
    ap.add_argument("--id", type=int, required=True, help="manifest id, or array task id for the checks")
    ap.add_argument("--stream", choices=["err", "out"], default="err")
    ap.add_argument("--telescope", action="store_true",
                    help="step 2: show Telescope's saved error output for this manifest's failed samples")
    ap.add_argument("--tail", type=int, default=60, help="lines to show (default: %(default)s)")
    args = ap.parse_args()
    cfg = load_config(args.config)

    if args.telescope:
        if args.step != "2":
            ap.error("--telescope needs --step 2")
        samples = [r["sample"] for r in read_manifest_rows(manifest_path(cfg, args.id))]
        paths = [os.path.join(cfg["project"], "output", "TELESCOPE", s, f"{s}_telescope.FAILED.log")
                 for s in samples]
        paths = [p for p in paths if os.path.isfile(p)]
    else:
        if args.step in ARRAYS:
            pattern = os.path.join(cfg["project"], "qc", "logs",
                                   f"{ARRAYS[args.step]}_*_{args.id}.{args.stream}")
        else:
            pattern = os.path.join(cfg["project"], "logs", f"step{args.step}",
                                   f"job_{args.id}-*.{args.stream}")
        paths = sorted(glob.glob(glob.escape(os.path.dirname(pattern)) + os.sep + os.path.basename(pattern)),
                       key=os.path.getmtime)[-1:]
    if not paths:
        print("no matching log")
        return 1
    for p in paths:
        print(f"==> {os.path.relpath(p, cfg['project'])} (last {args.tail} lines)")
        print(tail(p, args.tail))
    return 0


if __name__ == "__main__":
    sys.exit(main())
