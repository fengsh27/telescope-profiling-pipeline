---
name: telescope
description: Run the two-step Bowtie2 -> Telescope HERV/LINE quantification pipeline on a Slurm cluster, from paired FASTQ or aligned BAM (e.g. GDC) input. Use when asked to set up or verify the pipeline's conda environment, validate FASTQ files, determine library strandedness / Telescope --stranded_mode, build manifests, generate step-1 (BOWTIE) or step-2 (TELESCOPE) job scripts, or submit/resubmit those jobs. Covers conda env creation from environment.yml, gzip integrity checks, strandedness calls, BAM->FASTQ conversion, 4-sample manifests, SLURM script generation, and guarded batch submission. Works from script output only; never opens sequencing data, count tables or sample lists.
---

# Telescope pipeline

## Data protection: read this first

The samples may be controlled-access human data. Everything you read goes to an
AI provider, so you **run the scripts and never look at the data**. The scripts
read the data on the cluster and print only totals, manifest numbers and job ids.

**Never open, print, copy, search, change or delete** (with any tool, command or
code you write):

- reads and alignments: FASTQ, BAM, SAM, CRAM, and anything in `tmp_<N>/` or the
  job scratch directory
- results: `*-TE_counts.tsv`, `*-run_stats.tsv`, bowtie2 logs, merged matrices
- files that name samples: `manifests/`, `qc/*.tsv`, `output/*/logs_<N>.tsv`,
  `logs/step2_resources.tsv`, the rows of `bam_table`, listings of `samples_dir`
- raw job logs: use `show_log.py`, which filters them

**Do instead:**

| need | use |
|---|---|
| progress, health check | `project_status.py` |
| strandedness totals | `check_strandedness_report.py` (without `--list`) |
| why a job failed | `sacct` for the state, then `show_log.py` |
| a per-sample answer | give the user the command to run in their own terminal |

Rules:

- Under Claude Code the scripts replace sample names, input names, read names and
  sequences with `[sample]`, `[read]`, `[sequence]`. **Never set
  `TELESCOPE_HIDE_SAMPLES=0`, unset `CLAUDECODE`, or write code to get around
  this**, and do not suggest it as a workaround.
- `--list`, and `--out` of any report, write per-sample files for the user. Do
  not open them afterwards.
- If the user pastes or asks for sample-level data, remind them that it is sent
  to the AI provider, and that their data use agreement may not allow it.
- Never analyse counts in this skill. It ends when the counts exist.
- Before the first run in a project, check that `.claude/settings.json` has the
  deny rules of `claude-settings.example.json`. If not, offer to add them.

## Overview

Commands below are written relative to the repository. When the skill is installed
in `~/.claude/skills/telescope`, use that directory's `scripts/` and run from the
project directory.

Two steps, one manifest at a time:

| step | workflow | reads | writes | typical cost |
|------|----------|-------|--------|--------------|
| 1 | `BOWTIE` | a FASTQ pair **or** a BAM per sample (BAM → FASTQ inside the job) | `tmp_<N>/<sample>.bam` (aligner order, no index) + `tmp_<N>/<sample>.stranded_mode` | 24 cpu, 64 G, ~12–36 h |
| 2 | `TELESCOPE` | `tmp_<N>/*.bam` + `.stranded_mode` | `output/TELESCOPE/<sample>/<sample>-TE_counts.tsv` | 12 cpu, 47 G, 1–3 days |

Step 2 deletes `tmp_<N>` only after every sample in that manifest has a counts
file, so `tmp_<N>` is the handoff between the steps and the rerun safety net.

The same procedure written for a human operator, with worked examples, is
the repository's `RUNBOOK.md`. Keep the two in step: a change to a script's
flags or to a rule below belongs in both files.

Order of work: **setup_env → check_fastq (FASTQ only) → check_strandedness →
make_manifests → make_jobs → submit step 1 → submit step 2.**

## Input: FASTQ or BAM

Set `input_type` in the config:

- `"fastq"` (default) — pairs `<sample>_1.fastq.gz` / `_2.fastq.gz` in `samples_dir`.
- `"bam"` — one BAM per row of `bam_table`, a TSV with a sample column
  (`bam_sample_col`, default `id`) and a path column (`bam_path_col`, default
  `path`). Ask the user for its path and column names; do not read its rows.

`done_marker` (e.g. `/path/results/{sample}.done`) is touched when a sample's
counts exist. A download tool may use such markers to delete inputs, so set it
only when the user asks.

Step 1 converts BAM rows with `samtools collate | samtools fastq` into the
job's scratch directory (`code/lib/bam_input.py`). It keeps unmapped reads, drops
secondary/supplementary and vendor-QC-fail records (`bam2fq_exclude_flags`,
default `0xB00`), writes reverse-strand reads back in sequencing orientation,
and **fails the sample** unless R1 = R2 > 0 and 2×pairs + singletons equals the
BAM's primary reads — samtools itself exits 0 even when it writes nothing.
Paired-end only; single-end BAMs are refused.

## Before anything else: read the config

Every script takes `--config <path>` (default `./telescope.config.json`).
If the project has no config yet, copy `config.example.json` and edit it.
**Never hardcode paths into a command — put them in the config**, so the
scripts agree with each other and with whatever ran last month.

```bash
cp skills/telescope/config.example.json telescope.config.json
```

**Cluster settings live in the site file**, `~/.config/telescope-pipeline/site.json`
(or `$TELESCOPE_SITE_CONFIG`), not in the repository: account, partition, other
sbatch options, modules, job scratch, memory limits. If it does not exist, copy
`site.example.json` there and ask the user for the values; never guess an account
or partition. Project config keys override it; an empty string means "not set".

**Never write account, partition, user or project names, or real paths, into files,
commit messages or pull requests of this repository.** Use `/path/to/...` and
`MYPROJECT`. Before committing, run `python3 .githooks/check_private.py --all` and make
sure `git config core.hooksPath` is `.githooks`. Never bypass it with `--no-verify`.

**Snapshot the code into the project** and point `code_dir` at the copy, not
at this checkout. Jobs read `code_dir` when they start, so a branch switch or
pull while jobs are queued silently changes what they run:

```bash
cp -r code <project>/code && git rev-parse --short HEAD > <project>/code/SNAPSHOT_OF
```

**Python.** Every script runs under the env's Python 3.6 and the system 3.9.
`check_strandedness.py` needs the env active for its tools (samtools, RSeQC,
kallisto). When editing, stay 3.6-compatible: no `capture_output=`/`text=`
in `subprocess.run` (use `stdout=PIPE, stderr=PIPE, universal_newlines=True`),
no walrus operator, no `dict | dict`.

## 0. Make sure the conda environment exists

```bash
python skills/telescope/scripts/setup_env.py --config telescope.config.json
```

Every job script and `check_strandedness.py` begin with `module load
<conda_module>` (if set) and `conda activate <conda_env>`, and die within seconds if the env
is missing. `setup_env.py` creates `conda_env` from `environment.yml` when it
does not exist, then activates it and verifies every tool the pipeline shells
out to (telescope, bowtie2, samtools, trim_galore, cutadapt, pigz, kallisto,
`infer_experiment.py`, `check_strandedness`) and every module `code/lib`
imports, plus a `ctypes` load of Telescope's C extension. `submit.py` runs the
existence check too and refuses a batch when the env is absent.

- `--check` — verify only, never create (exit 1 if missing or broken)
- `--dry-run` — say whether it would create
- `--recreate` — remove and rebuild. **Only while no job that activates this
  env is queued or running**: a job activates the env at start time.
- `--env-file` — build from another YAML (default: the skill's)

Creating takes 10–30 min on a login node (solve, then `pip` compiles
Telescope's Cython extension and RSeQC's deps; the system `gcc` suffices).
It is a once-per-user task, not a per-project one: the env name is in the
config (`conda_env`, default `telescope_profiling_pipeline`) and all projects share it.

`environment.yml` pins the versions the cohorts were run with: Python 3.6.10,
telescope-ngs at commit `4cf1859` (from git), bowtie2 2.5.4, samtools 1.9,
Trim Galore 0.6.10 / cutadapt 3.5, kallisto 0.44.0, RSeQC 5.0.4,
how-are-we-stranded-here 1.0.1, pysam 0.15.2, numpy 1.16.3, pandas 1.1.3.
Jupyter and the plotting packages in `requirements.txt` are not part of it;
the pipeline never imports them. Do not bump Python: the pinned py36 builds
are the ones the results were produced with.

**Compiler.** Some clusters export `CC=icc` in login shells, and pip honours it
when it compiles Telescope's Cython extension. Such an extension loads only with
the Intel runtime preloaded; step 2 does that when `intel_cmplr_root` is set (with
`intel_module`). `setup_env.py` exports `CC=gcc CXX=g++`, so an env it builds does
not need this, and it reports which case an env is in.

## 1. Validate the FASTQ files

```bash
python skills/telescope/scripts/check_fastq.py --config telescope.config.json
```

Runs `gzip -t` on every `*.fastq.gz` in `samples_dir` and writes
`qc/fastq_check.tsv` (`path  size  mtime  status  detail`).

`gzip -t` decompresses the whole file. At ~10 GB per file and a few thousand
files this is tens of TB of I/O — **do not run it unqualified on a login node.**
Pick one:

- `--slurm` — generate and submit a job array, one task per chunk of files.
  This is the right default for a full cohort. Add `--array-chunk N` to set
  files per task (default 20) and `--submit` to actually submit.
- `-j N` — local parallel check. Fine for a pilot or a handful of re-downloads.
- `--sample-only SL123,SL456` — check named samples only.

Results are cached by `(path, size, mtime)`, so re-running skips files that
already passed. Use `--recheck` to force.

Read the summary it prints. `status=BAD` means the transfer is corrupt and the
sample must be re-downloaded — it will not fail until hours into bowtie2
otherwise.

## 2. Decide each sample's Telescope `--stranded_mode`

```bash
conda activate telescope_profiling_pipeline
python skills/telescope/scripts/check_strandedness.py -j 8               # BAMs: ~20 s each, fine here for a batch
python skills/telescope/scripts/check_strandedness.py --slurm --submit   # large FASTQ cohorts, as an array
python skills/telescope/scripts/check_strandedness.py --merge            # after the array finishes
```

Writes `qc/strandedness.tsv` (cached by input path, size, mtime) with, per
sample: the fraction of reads explained by RF (`1+-,1-+,2++,2--`) and FR
(`1++,1--,2+-,2-+`), the call, and — for BAMs — the sequencing centers in the
`@RG` header.

| input | method | time |
|---|---|---|
| BAM | RSeQC `infer_experiment.py` on its own alignments | ~20 s |
| FASTQ | `check_strandedness` (kallisto pseudo-alignment + `infer_experiment.py`); the kallisto index is built **once** at `kallisto_index` | ~1–2 min (+10 min once for the index) |

Calls (`code/lib/strandedness.py`, the same code step 1 uses): RF share of the
informative reads ≥ 0.8 → `RF`; ≤ 0.2 → `FR`; 0.35–0.65 → `None`; otherwise
`UNCLEAR`, which Telescope runs as `None` (counts both strands; never wrong about
orientation). UNCLEAR usually means libraries from different protocols merged
in one BAM (e.g. one centre stranded, another unstranded).

**Show the user the report before building manifests.** Strandedness follows the
sequencing protocol, not the project: one cohort can hold both kinds. Never set
one value for a cohort.

To force a value, the user adds `sample<TAB>stranded_mode<TAB>reason` to
`qc/strandedness_overrides.tsv`; overrides win over measured calls.

The report can be re-printed or saved at any time without re-checking:

```bash
python skills/telescope/scripts/check_strandedness_report.py                       # the summary above
python skills/telescope/scripts/check_strandedness_report.py --out qc/strandedness_report.txt
python skills/telescope/scripts/check_strandedness_report.py --list --format tsv --strand RF --out rf.tsv   # per-sample file for the user; do not open it
python skills/telescope/scripts/check_strandedness_report.py --manifests            # mode(s) in each manifest
```

`--list` shows each sample's *effective* mode (override > measured) and its
source; `--manifests` flags manifests that mix modes.

## Running only samples of one strandedness

Strandedness is a per-sample property, and you may want to run (or re-run)
only, say, the unstranded samples. `make_manifests.py` always keeps samples of
the same mode together, so every manifest has one mode, and
`submit.py --step N --ids A-B --strand None` submits, within `--ids`, only the
manifests of that mode and lists the rest as skipped. Step 2 reads the mode
Telescope will actually get (`tmp_<N>/<sample>.stranded_mode`), step 1 the
manifest column. A manifest that mixes modes (built before manifests were
grouped) is skipped, never half-run; `--manifests` in the report shows them.

`--strand` **selects** samples; it never changes a sample's mode. To change
what Telescope is told, use `qc/strandedness_overrides.tsv` and rebuild the
manifests (or re-run step 1) for that sample.

## 3. Generate manifests

```bash
python skills/telescope/scripts/make_manifests.py --config telescope.config.json
```

Pairs `_1`/`_2` (or `_R1`/`_R2`) by prefix — or reads `bam_table` — sorts,
and writes `manifests/manifest_<N>.tsv` with `samples_per_manifest` (default 4)
samples each, columns `sample fq1 fq2 bam stranded_mode` (a row uses fq1+fq2
or bam). Samples with no mate go to `manifests/UNPAIRED.txt` and are excluded.

`stranded_mode` comes from `qc/strandedness.tsv` / the overrides, and each
manifest holds samples of one mode only. Samples without a current call are left
out and listed; `--allow-missing-strand` includes them with a blank mode that is
**measured inside step 1**. Old three-column manifests still run; their modes are
measured in step 1.

**Manifest indices are permanent.** Job scripts, `tmp_<N>` directories, log
filenames and `logs_<N>.tsv` are all keyed to them, so renumbering silently
divorces finished work from its manifest. The script therefore refuses to touch
existing manifests unless told:

- default — writes only if `manifests/` has none; otherwise reports and exits
- `--append` — keeps every existing manifest byte-for-byte and adds only
  newly-discovered samples, numbered from the current maximum + 1
- `--force` — rewrites everything. Only for a project with no submitted jobs.

Add `--require-qc` to include only samples that passed step 1's `gzip -t`.

## 4. Generate job scripts

```bash
python skills/telescope/scripts/make_jobs.py --config telescope.config.json --step both
```

Renders `templates/step1.sh.tmpl` and `templates/step2.sh.tmpl` into
`jobs_step1/job_<N>.sh` and `jobs_step2/job_<N>.sh`, one per manifest,
`chmod 750`.

Like manifests, existing scripts are not overwritten by default:

- default — writes only the scripts that do not exist yet
- `--force` — rewrite all. Safe only for jobs that have not been submitted;
  a queued job reads its script at start time, so rewriting under a pending
  job changes what runs.
- `--ids 233-332` — restrict to a range or comma list
- `--dry-run` — print what would be written

Run this again after editing a template, with `--ids` limited to unsubmitted
manifests.

## 5. Submit

```bash
python skills/telescope/scripts/submit.py --config telescope.config.json \
    --step 2 --ids 233-332
```

**Only submit when the user has explicitly asked for it, and only the range
they named.** These jobs run for days and consume real allocation; never
submit "the rest" on your own initiative.

Preflight runs first and aborts the whole batch if anything fails:

| check | step 1 | step 2 |
|-------|--------|--------|
| conda env `conda_env` exists (else: run `setup_env.py`) | ✓ | ✓ |
| job script exists and `bash -n` passes | ✓ | ✓ |
| manifest exists | ✓ | ✓ |
| every input present and non-empty | FASTQ pair or BAM | `tmp_<N>/<s>.bam` |
| valid `stranded_mode` | manifest value (blank = measured in job) | `tmp_<N>/<s>.stranded_mode` |
| output not already complete | — | `-TE_counts.tsv` absent |
| not already in the queue | ✓ | ✓ |
| resource directives uniform across the batch | ✓ | ✓ |

Useful flags: `--dry-run` (preflight only), `--allow-partial` (submit the
manifests that pass instead of aborting), `--max N` (cap the batch),
`--no-auto-size` (step 2: keep the script's `--mem`/`--cpus`), `--strand MODES`
(only manifests whose samples all have those modes; mixed ones are skipped).

**`submit_group`** (site file, optional) submits through `sg <group> -c "sbatch ..."`.
A job runs under the user's current Unix group whatever `--account` says, which
matters where job scratch or quotas follow the group.

**Step 2 is sized per manifest.** Telescope's peak memory grows with sample
size (pilot: ~68 GB alone for a 285 M-pair sample; four ~80 M-pair samples fit
in 47 G). `submit.py --step 2` reads each remaining sample's read pairs from
`output/BOWTIE/<s>/<s>_bowties2.log`, estimates its peak as
`s2_mem_base_gb + s2_mem_gb_per_mpairs × M pairs`, and requests the sum over the
samples that run at once × `s2_mem_margin`. If the site file sets
`max_mem_per_cpu_mb`, cpus are raised to cover the memory. If even
`max_cpus_per_job` is too little it lowers concurrency (`S2_CONCURRENT_OVERRIDE`). The plan is printed in
`--dry-run` and recorded in `logs/step2_resources.tsv`. Step 2 therefore cannot
be pre-queued with `afterok`: submit it once step 1 has finished.

The default coefficients are deliberately generous (two pilot data points).
Each sample's real peak is now logged as `telescope_max_rss_gb` (from
`/usr/bin/time -v`) in `output/TELESCOPE/logs_<N>.tsv` and
`<sample>_telescope_summary.tsv`; refit the two coefficients from those after
the first few dozen manifests.

On success it prints `submitted=N failed=0 range=<first>..<last>`. Record that
range — it is how the jobs are found later with `sacct`.

**Submit step 2 after step 1 has finished**, with `submit.py --step 2 --ids …`;
its sizing needs step 1's read counts. Keep a small table of manifest →
step-1 job → step-2 job in the project; job ids are how cost and failures are
traced later.

**A killed step-2 job keeps its finished samples.** Each sample is copied to
`output/TELESCOPE/<sample>/` (via `<sample>.partial`, then renamed) the moment
it finishes, and a re-submitted step 2 skips samples whose counts are already
there. Resubmitting after a failure therefore only redoes what was lost.

## Facts that are easy to get wrong

- **Partitions with `MaxMemPerCPU`** allocate and bill extra cpus when `--mem` is
  more than cpus × that limit. Set `max_mem_per_cpu_mb` so `submit.py` sizes within
  it; `make_jobs.py` warns when the configured values exceed it.
- **`job_scratch`** needs 75–230 GB per step-1 job. Each job makes its own
  directory there and removes it at the end; a job killed at its time limit may
  leave it behind. Node-local `/tmp` is usually too small.
- **`telescope assign --ncpu > 1` is broken.** Parallelism is per-sample:
  `--telescope_n_samples` runs the manifest's samples as concurrent processes,
  each single-threaded.
- **Keep the `ctypes.CDLL` probe in the step-2 template.** It loads Telescope's C
  extension before any work starts; without it a broken env fails hours in.
- Step 2 captures `run.py`'s exit status into `$rc` instead of letting
  `set -e` fire, so results are always copied back before the job reports
  failure. A one-sample failure previously discarded a whole manifest's worth
  of finished work. Keep that ordering in any template edit.

## Stranded mode: step 2 never guesses

Before this change the pipeline ran `check_strandedness` in step 1 and threw
the result away (its mapping only knew `unstranded`, and step 2 never read it),
so **every sample ran Telescope's default `--stranded_mode None`**. Counts from
before this change (30 September 2026) are unstranded counts; do not mix them with
stranded ones.

Now step 1 writes the decided mode to `tmp_<N>/<sample>.stranded_mode`, step 2
passes it to `telescope assign --stranded_mode`, and a sample without a valid
mode fails in step 2 (and in `submit.py --step 2` preflight) instead of running
as `None`. The mode used is recorded in `output/TELESCOPE/logs_<N>.tsv`.

## BAM order: never coordinate-sort the step-1 BAM

Telescope's `alignment.fetch_bundle` groups **consecutive** records by
`query_name`, so all alignments of a read pair must be contiguous. Bowtie2's
own output already is (also with `-p > 1`), so step 1 writes it straight to BAM
with `samtools view -b` — no sort, no `.bai` (such a BAM cannot be indexed, and
Telescope reads it front to back). `samtools sort -n` gives identical counts
but costs a full sort of a `-k 100` BAM; a **coordinate** sort scatters each
read's alignments so nearly every record becomes its own fragment and
multi-mappers are counted as unique. `telescope()` refuses a BAM whose header
says `SO:coordinate`.

Cohorts quantified before this change (24 September 2026) used coordinate-sorted BAMs. Their counts are biased and must not
be mixed with counts from the current pipeline — redo steps 1 and 2 for the
whole cohort.

Health check — with correct grouping, `total_fragments` in
`<sample>-run_stats.tsv` equals the read-pair count on the first line of
`output/BOWTIE/<sample>/<sample>_bowties2.log`. A coordinate-sorted run shows
several times more fragments than pairs. `project_status.py` runs this check and
reports totals and manifest numbers.

## Known issues

- Pandas reads the stranded mode `None` in `logs_<N>.tsv` as NaN; pass
  `keep_default_na=False` when reading the logs.

## Diagnosing a failed job

1. `sacct -j <jobid> -o JobID,State,Elapsed,MaxRSS,ExitCode -S <date> -E now`
2. `python skills/telescope/scripts/show_log.py --step <N> --id <M>` — the end of the
   error log, filtered. Never open the raw log. `--step strandedness` and
   `--step fastq` show the array jobs of the two checks.
3. For step 2, add `--telescope` to see Telescope's own error output for the
   samples that failed.
4. `tmp_<M>` is kept whenever a job fails, so a rerun is just resubmitting
   `jobs_step2/job_<M>.sh`.

Two cautions from this pipeline's history:

- `sacct`'s **`MaxRSS` is the peak of a single process, not the sum** across
  the concurrent samples. It does not prove or disprove memory exhaustion on
  its own.
- Failures that correlate with sample size are not automatically caused by
  sample size. A batch of large-sample jobs once failed together and every one
  succeeded unchanged on resubmission; the size ordering was a coincidence of
  which jobs were running during a filesystem event. **Resubmit once before
  theorising.**

## Files

```
skills/telescope/
  SKILL.md                    this file
  config.example.json         copy to <project>/telescope.config.json and edit
  site.example.json           copy to ~/.config/telescope-pipeline/site.json and edit
  claude-settings.example.json  deny rules for <project>/.claude/settings.json
  environment.yml             the conda env (pinned); setup_env.py builds from it
  scripts/
    _common.py                config loading, id ranges, manifest parsing, conda helpers
    setup_env.py              create conda_env from environment.yml if missing, verify tools
    check_fastq.py            gzip -t sweep, cached, local or Slurm array
    check_strandedness.py     stranded_mode per sample -> qc/strandedness.tsv
    check_strandedness_report.py  print/save that report; per-sample and per-manifest views
    make_manifests.py         FASTQ pairs or bam_table -> manifest_<N>.tsv, one stranded mode per manifest
    make_jobs.py              templates -> jobs_step{1,2}/job_<N>.sh
    submit.py                 preflight + sbatch a named range
    project_status.py         finished totals and health check, no sample names
    show_log.py               end of a job log, filtered
    _privacy.py               hides sample names and reads from AI assistants
  templates/
    step1.sh.tmpl             BOWTIE
    step2.sh.tmpl             TELESCOPE
```

Scripts that create or submit something accept `--dry-run`, except
`check_fastq.py`. Use it.
