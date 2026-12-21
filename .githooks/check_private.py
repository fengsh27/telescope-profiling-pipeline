#!/usr/bin/env python3
"""Stop private settings from being committed.

    git config core.hooksPath .githooks      # enable once per clone
    python3 .githooks/check_private.py --all # check every tracked file now

Looks in staged files, or in a commit message (--message FILE), for:

  * account, submit_group and intel_cmplr_root from your site file
  * your user name and home directory
  * every entry of "private_terms" in your site file (project names, partition, ...)
  * absolute paths under /home, /users, /fs or /scratch
  * private or generated files (.gitignore rules) added with `git add -f`

Matches are case-insensitive. The value itself is never printed, only what kind
it is and where. Standard library only, Python 3.6 compatible.
"""

import argparse
import getpass
import json
import os
import re
import subprocess
import sys

SITE = os.path.expanduser(os.environ.get("TELESCOPE_SITE_CONFIG")
                          or "~/.config/telescope-pipeline/site.json")
# requirements.txt holds conda's own public build paths.
PATHS = re.compile(r"(?<![\w.~}>])/(?:home(?!/conda/)|users|fs|scratch)/[A-Za-z0-9_$]", re.I)
MIN_LEN = 4      # shorter values would match ordinary words


def git(*args):
    p = subprocess.Popen(("git",) + args, stdout=subprocess.PIPE)
    out = p.communicate()[0]
    if p.returncode != 0:
        sys.exit("check_private: git %s failed" % args[0])
    return out


def names(raw):
    return [os.fsdecode(n) for n in raw.split(b"\0") if n]


def private_terms():
    terms = [("user name", getpass.getuser()), ("home directory", os.path.expanduser("~"))]
    if not os.path.isfile(SITE):
        print("check_private: no site file, so account and project names are not checked", file=sys.stderr)
        return terms
    try:
        with open(SITE) as f:
            site = json.load(f)
    except ValueError:
        sys.exit("check_private: the site file is not valid JSON")
    terms += [(k, site.get(k)) for k in ("account", "submit_group", "intel_cmplr_root")]
    extra = site.get("private_terms", [])
    if not isinstance(extra, list):
        sys.exit("check_private: private_terms must be a list")
    return terms + [("private_terms", t) for t in extra]


def scan(where, text, terms, found):
    for n, line in enumerate(text.splitlines(), 1):
        low = line.lower()
        kinds = sorted({k for k, v in terms if v in low})
        if PATHS.search(line):
            kinds.append("absolute path")
        if kinds:
            found.append("%s:%d: %s" % (where, n, ", ".join(kinds)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true", help="check every tracked file, not only staged changes")
    ap.add_argument("--message", metavar="FILE", help="check a commit message instead")
    args = ap.parse_args()
    terms = [(k, v.lower()) for k, v in private_terms() if isinstance(v, str) and len(v) >= MIN_LEN]
    found = []
    if args.message:
        with open(args.message, encoding="utf-8", errors="replace") as f:
            # git drops comment lines, and everything below the scissors line
            body = f.read().split("# ------------------------ >8", 1)[0]
        scan("commit message", "\n".join("" if ln.startswith("#") else ln for ln in body.splitlines()),
             terms, found)
    else:
        os.chdir(os.fsdecode(git("rev-parse", "--show-toplevel")).rstrip("\n"))
        files = names(git("ls-files", "-z") if args.all else
                      git("diff", "--cached", "--name-only", "--no-renames", "--diff-filter=ACMT", "-z"))
        ignored = set(names(git("ls-files", "-ci", "--exclude-standard", "-z")))
        for fn in files:
            if fn in ignored:
                found.append("%s: file type that must stay out of the repository" % fn)
            scan("file name " + fn, fn, terms, found)
            scan(fn, git("show", ":" + fn).decode("utf-8", "replace"), terms, found)
    if found:
        print("Private settings found; nothing was committed:", file=sys.stderr)
        for f in found:
            print("  " + f, file=sys.stderr)
        print("Replace them with placeholders such as /path/to/project or MYPROJECT.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
