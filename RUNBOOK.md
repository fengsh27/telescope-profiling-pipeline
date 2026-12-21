# Runbook: running the Telescope pipeline by hand

This is the manual mode. Everything in `skills/telescope/` is plain Python
run from a shell on your cluster's login node; nothing needs Claude Code. The skill's
`SKILL.md` is the same procedure written for Claude; this file is written for
a person. The two always run identical code.

Seven commands, in order, every one reading the same config file:

| # | command | does | run on |
|---|---------|------|--------|
| 0 | `setup_env.py` | create + verify the conda env (once per user) | login node |
| 1 | `check_fastq.py` | `gzip -t` every FASTQ (FASTQ cohorts only) | Slurm array |
| 2 | `check_strandedness.py` | decide each sample's `--stranded_mode` | login node (BAM) or array (FASTQ) |
|   | `check_strandedness_report.py` | show or save that report; list samples or manifests by mode | login node |
| 3 | `make_manifests.py` | 4 samples per `manifests/manifest_<N>.tsv` | login node |
| 4 | `make_jobs.py` | render `jobs_step{1,2}/job_<N>.sh` | login node |
| 5 | `submit.py --step 1` | preflight + `sbatch` step 1 (bowtie2) | login node |
| 6 | `submit.py --step 2` | preflight + size + `sbatch` step 2 (Telescope) | login node, after step 1 finishes |
|   | `project_status.py` | finished totals and health check | login node |
|   | `show_log.py` | end of a job's log | login node |

Every script takes `--config <path>`. Those that create or submit something also
take `--dry-run`, except `check_fastq.py`. Use `--dry-run` first every time; it costs nothing and prints exactly what
would happen.

---

## 0. One-time setup

### 0.1 Get the code

```bash
git clone https://github.com/fengsh27/telescope-profiling-pipeline.git
cd telescope-profiling-pipeline
```

Then describe your cluster once, in a file outside the repository:

```bash
mkdir -p ~/.config/telescope-pipeline
cp skills/telescope/site.example.json ~/.config/telescope-pipeline/site.json
```

| key | value |
|-----|-------|
| `account`, `partition` | your Slurm account and partition; empty = cluster default |
| `sbatch_extra` | other sbatch options as a list, e.g. `["--qos=long"]` |
| `job_scratch` | job-private scratch, expanded inside the job, e.g. `"$TMPDIR"`; needs 75–230 GB per step-1 job. Empty = `<project>/job_scratch` |
| `submit_group` | Unix group to submit as, if scratch or quotas follow the group |
| `conda_module` | module that provides conda; empty if conda is on `PATH` |
| `max_mem_per_cpu_mb`, `max_cpus_per_job` | `MaxMemPerCPU` and `MaxCPUsPerNode` from `scontrol show partition`, if set; otherwise 0 |
| `private_terms` | words that must never be committed, such as project names |
| `intel_module`, `intel_cmplr_root` | only if Telescope's extension was built with Intel icc |

`TELESCOPE_SITE_CONFIG` can point at another file. A key in the project config
overrides the site file; an empty string counts as not set.

Both files hold private settings, so keep them out of the repository. If you
commit to it, first run `git config core.hooksPath .githooks`, which blocks commits
that contain them (see the README).

### 0.2 Create the project directory and its config

One project directory per cohort (or per download batch), on a large file system:

```bash
PROJ=/path/to/projects/MYPROJECT
mkdir -p $PROJ
cp skills/telescope/config.example.json $PROJ/telescope.config.json
```

Snapshot the pipeline code **into the project** and point `code_dir` at the
copy. Jobs copy `run.py` and `lib/` from `code_dir` when they *start*, so a
`git pull` or branch switch in this checkout while jobs are queued would
silently change what they run:

```bash
cp -r code $PROJ/code
git rev-parse --short HEAD > $PROJ/code/SNAPSHOT_OF
```

Edit `$PROJ/telescope.config.json`. The keys you must set:

| key | value |
|-----|-------|
| `project` | `$PROJ` |
| `code_dir` | `$PROJ/code` (the snapshot, not this checkout) |
| `ref_dir` | your reference directory |
| `index_dir` | your bowtie2 index directory |
| `job_prefix` | short tag for job names, e.g. `mybams` (jobs become `mybams_s1_<N>`, `mybams_s2_<N>`) |
| `input_type` + input | see the two examples below |
| `done_marker` | optional; `/path/results/{sample}.done`, touched when a sample's counts exist. Leave `""` for pilots whose inputs must not be cleaned up |

**Example A — a BAM cohort** (`done_marker` files can tell a download tool which
inputs are finished with):

```json
{
  "project":    "/path/to/projects/MYBAMS",
  "code_dir":   "/path/to/projects/MYBAMS/code",
  "ref_dir":    "/path/to/references/REF",
  "index_dir":  "/path/to/references/Indexes",
  "input_type": "bam",
  "bam_table":  "/path/to/downloads/files.tsv",
  "job_prefix": "mybams",
  "done_marker": "/path/to/downloads/results/{sample}.done"
}
```

`bam_table` is any TSV with a sample column (`bam_sample_col`, default `id`)
and a path column (`bam_path_col`, default `path`).

**Example B — a FASTQ cohort** (pairs `<sample>_1.fastq.gz` / `_2.fastq.gz`;
change `fastq_suffix_1/2` for `_R1`/`_R2` naming):

```json
{
  "project":     "/path/to/projects/MYCOHORT",
  "code_dir":    "/path/to/projects/MYCOHORT/code",
  "ref_dir":     "/path/to/references/REF",
  "index_dir":   "/path/to/references/Indexes",
  "input_type":  "fastq",
  "samples_dir": "/path/to/MYCOHORT/fastq",
  "fastq_suffix_1": "_R1.fastq.gz",
  "fastq_suffix_2": "_R2.fastq.gz",
  "job_prefix":  "mycohort"
}
```

Everything else has a default (see `config.example.json`): 4 samples per manifest, step 1 = 24 cpu / 64G / 96 h,
step 2 = 12 cpu / 47G / 144 h with 4 samples at a time.

### 0.3 Create the conda environment

```bash
cd $PROJ
python /path/to/telescope-profiling-pipeline/skills/telescope/scripts/setup_env.py --config telescope.config.json
```

Creates `telescope_profiling_pipeline` from `skills/telescope/environment.yml` if it does
not exist (10–30 min: conda solve, then pip compiles Telescope's Cython
extension) and then verifies every tool and module inside it. The output ends
with `env telescope_profiling_pipeline is ready`. Rerun with `--check` any time to verify
without creating. Once per user; all projects share the env.

If you create the env by hand instead, `export CC=gcc CXX=g++` first: some
clusters export `CC=icc`, and an icc-built Telescope extension loads only with the
Intel runtime preloaded.

For the rest of this file, `S=/path/to/telescope-profiling-pipeline/skills/telescope/scripts`
and all commands run from `$PROJ`.

---

## 1. FASTQ integrity (FASTQ cohorts only)

```bash
python $S/check_fastq.py --config telescope.config.json --slurm            # writes the array script, shows the plan
python $S/check_fastq.py --config telescope.config.json --slurm --submit   # submits it
# ... wait for the array (squeue -u $USER) ...
python $S/check_fastq.py --config telescope.config.json --merge            # folds results into qc/fastq_check.tsv
```

`gzip -t` decompresses every file, tens of TB for a cohort, so use the array.
For a handful of files `-j 8` checks locally. Results are cached by path,
size and mtime, so rerunning only checks new or changed files. `status=BAD`
means re-download that sample; it would otherwise fail hours into bowtie2.

BAM cohorts skip this step.

## 2. Strandedness

```bash
module load <conda module>        # if your cluster needs one
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate telescope_profiling_pipeline

python $S/check_strandedness.py --config telescope.config.json -j 8                # BAMs: ~20 s each, run here
python $S/check_strandedness.py --config telescope.config.json --slurm --submit    # large FASTQ cohorts
python $S/check_strandedness.py --config telescope.config.json --merge             # after that array finishes
```

Writes `qc/strandedness.tsv` and prints a report like:

```
called : 1000
  telescope --stranded_mode None   41
  telescope --stranded_mode RF    959

by sequencing center (BAM @RG CN):
  CENTER_A                 RF    612
  CENTER_B                 None   31
  ...
next: make_manifests.py
```

**Read the report.** Strandedness follows the sequencing protocol, not the
project, so one cohort can hold both kinds. `UNCLEAR` samples
(mixed or weakly stranded libraries) run as `None`, which counts both strands
and is never wrong about orientation. To force a value, add a line
`sample<TAB>stranded_mode<TAB>reason` to `qc/strandedness_overrides.tsv` and
rerun; overrides win over measured calls.

The report can be shown again, or saved, without re-checking anything:

```bash
python $S/check_strandedness_report.py --config telescope.config.json                     # summary
python $S/check_strandedness_report.py --config telescope.config.json --out qc/strandedness_report.txt
python $S/check_strandedness_report.py --config telescope.config.json --list               # every sample
python $S/check_strandedness_report.py --config telescope.config.json --list --strand None,UNCLEAR
python $S/check_strandedness_report.py --config telescope.config.json --list --format tsv --strand RF --out rf_samples.tsv
python $S/check_strandedness_report.py --config telescope.config.json --manifests          # mode(s) per manifest
```

`--list` prints each sample's effective mode (an override beats the measured
call) with its source. `--manifests` shows what each manifest contains and
flags manifests that mix modes.

## 3. Manifests

```bash
python $S/make_manifests.py --config telescope.config.json --dry-run
python $S/make_manifests.py --config telescope.config.json
```

Splits the samples into manifests of 4. Samples with the same stranded mode
are kept together, so a manifest never mixes modes; the output tells you
which manifests hold which mode:

```
by stranded mode:
  None                   manifest_0..manifest_9    (38 samples)
  RF                     manifest_10..manifest_239 (919 samples)
```

Samples that have no strandedness call yet are left out and listed. Run
`check_strandedness.py` for them (or add them to the overrides file) and
rerun with `--append`. Two optional flags: `--require-qc` on FASTQ cohorts
keeps only files that passed step 1; `--allow-missing-strand` includes the
uncalled samples anyway and lets step 1 measure their mode in the job.

**Manifest numbers are permanent.** `tmp_<N>`, job scripts, Slurm logs and
`logs_<N>.tsv` are all keyed to them. The script refuses to touch existing
manifests unless told:

- default: writes only if `manifests/` is empty, otherwise reports and exits
- `--append`: keeps every existing manifest byte for byte, adds only new
  samples, numbered from max+1. Use this to add samples to a running project.
- `--force`: rewrites everything. Only for a project that has never submitted.

## 4. Job scripts

```bash
python $S/make_jobs.py --config telescope.config.json --step both
```

Renders the two templates into `jobs_step1/job_<N>.sh` and
`jobs_step2/job_<N>.sh`. Existing scripts are not overwritten; `--force`
rewrites them and `--ids 40-59` limits that to a range. A queued job reads its
script when it *starts*, so never `--force` the scripts of jobs that are
pending in the queue.

## 5. Submit step 1

```bash
python $S/submit.py --config telescope.config.json --step 1 --ids 0-19 --dry-run
python $S/submit.py --config telescope.config.json --step 1 --ids 0-19
```

Always name the range. To run only one strandedness, add `--strand None` (or
`RF`, `FR`, a comma list): within `--ids`, only the manifests of that mode are
submitted, and the others are listed as skipped. Preflight aborts the whole
batch if any manifest in it fails a check (env missing, script fails `bash -n`, an input missing or empty,
job already queued, scripts disagree on resources). `--allow-partial` submits
the ones that pass instead. On success it prints

```
submitted=20 failed=0 range=8426543..8426562
```

Record manifest → job id as you go; `jobs.tsv` with columns
`manifest  step1_job  step2_job  note` is the convention. Job ids are how
cost and failures are traced later with `sacct`.

Each job makes its own directory under `job_scratch` (75–230 GB of staged FASTQ
per step-1 job) and removes it at the end. A job killed at its time limit may
leave it behind; delete such directories once the job is gone. If scratch or
quotas follow the job's Unix group, set `submit_group`.

How many at once: step 1 takes 12–36 h per manifest at 24 cpus. Twenty to a
hundred at a time is normal; check `squeue -u $USER` and the account's
remaining allocation before submitting more.

## 6. Submit step 2

Wait until step 1 has **finished** for the manifests you want, then:

```bash
python $S/submit.py --config telescope.config.json --step 2 --ids 0-19 --dry-run
python $S/submit.py --config telescope.config.json --step 2 --ids 0-19
```

Step 2 cannot be pre-queued with `afterok`: `submit.py` reads each sample's
read-pair count from its bowtie2 log and sizes `--mem`/`--cpus` per manifest
(Telescope's memory grows with sample size; one 285 M-pair sample needed
~68 GB alone). The dry run prints the plan:

```
step-2 resources sized per manifest (est. peak = 4.0 GB + 0.25 GB per M pairs, x1.20):
  manifest  samples  conc       need   cpus      mem  largest
  0               4     4     109.5G     28     110G  91M pairs
  1               4     4      86.9G     23      90G  83M pairs
```

and the choice is recorded in `logs/step2_resources.tsv`. Preflight also
requires `tmp_<N>/<sample>.bam` and `tmp_<N>/<sample>.stranded_mode` for every
sample and skips manifests whose counts already exist. `--strand` works here
too, and reads the mode from those `.stranded_mode` files, i.e. the value
Telescope will actually be given.

`--strand` selects samples; it never changes a sample's mode. To change the
mode Telescope gets, edit `qc/strandedness_overrides.tsv`, then rebuild that
sample's manifest (or re-run its step 1 so the `.stranded_mode` file changes).

---

## While jobs run

```bash
squeue -u $USER -o "%.10i %.18j %.8T %.11M %R"          # what is running / pending
sacct -j <jobid> -o JobID,State,Elapsed,MaxRSS,ExitCode   # one job's fate
tail -f logs/step1/job_<N>-<jobid>.err                    # a job's live log
python $S/project_status.py                               # samples finished, health check
```

Step 2 copies each sample to `output/TELESCOPE/<sample>/` the moment it
finishes, so the finished count grows during the job. `tmp_<N>` is deleted only after
**every** sample in manifest N has a counts file; while it still exists the
manifest is unfinished or failed.

## Outputs

| path | contents |
|------|----------|
| `output/TELESCOPE/<sample>/<sample>-TE_counts.tsv` | final counts per locus (28,513 loci) |
| `output/TELESCOPE/<sample>/<sample>-run_stats.tsv` | Telescope run statistics |
| `output/BOWTIE/<sample>/<sample>_bowties2.log` | alignment summary; line 1 = read pairs |
| `output/{BOWTIE,TELESCOPE}/logs_<N>.tsv` | per-manifest status, timings, stranded mode used, `telescope_max_rss_gb` |
| `logs/step{1,2}/job_<N>-<jobid>.{out,err}` | Slurm logs |
| `logs/step2_resources.tsv` | memory plan per step-2 job |
| `qc/strandedness.tsv`, `qc/fastq_check.tsv` | QC results |

Reading `logs_<N>.tsv` with pandas: pass `keep_default_na=False`, or the
stranded mode `None` becomes NaN.

## Health check

With correct read grouping, `total_fragments` in a sample's run stats equals
the read-pair count on line 1 of its bowtie2 log. Several times more
fragments than pairs means a coordinate-sorted BAM got through (see below).

```bash
python $S/project_status.py
```

prints how many samples were checked and which manifests, if any, disagree.

---

## When a job fails

1. `sacct -j <jobid> -o JobID,State,Elapsed,MaxRSS,ExitCode`
2. `python $S/show_log.py --step <N> --id <M>`, or read
   `logs/step<N>/job_<M>-<jobid>.err`; the traceback is there.
3. Step 2: look for `output/TELESCOPE/<sample>/<sample>_telescope.FAILED.log`,
   Telescope's own stderr for that sample.
4. **Resubmit once before theorising.** A batch of large jobs once failed
   together and every one succeeded unchanged on resubmission; it was a
   filesystem event, not sample size.

Resubmitting is the same `submit.py` command with the failed ids. Step 1
reruns the manifest. Step 2 skips samples whose counts already exist and
redoes only what was lost; `tmp_<N>` is kept whenever a job fails, so the
BAMs are still there.

Two cautions:

- `sacct`'s `MaxRSS` is the peak of **one process**, not the sum over the
  four concurrent samples; it neither proves nor disproves memory exhaustion.
- If step 2 was killed for memory, raise `s2_mem_margin` in the config and
  resubmit. No need to regenerate job scripts: the memory sizing happens in
  `submit.py`, not in the template.

## Adding samples to a running project

```bash
# new BAMs appear in bam_table / new FASTQ in samples_dir
python $S/check_strandedness.py --config telescope.config.json -j 8        # only the new ones are checked
python $S/make_manifests.py --config telescope.config.json --append
python $S/make_jobs.py --config telescope.config.json --step both          # only the new scripts are written
python $S/submit.py --config telescope.config.json --step 1 --ids <new range>
```

---

## Rules that protect the results

These are enforced by the code; this list exists so nobody edits them away.

- **Telescope always gets an explicit `--stranded_mode`.** Step 1 writes it
  next to each BAM; step 2 refuses a sample without one. Counts produced
  before this existed (30 September 2026) are unstranded
  counts; do not mix them with current results.
- **Never coordinate-sort the step-1 BAM.** Telescope groups consecutive
  records by read name; a coordinate sort makes almost every alignment its
  own fragment and multi-mappers count as unique. Step 1 writes bowtie2's raw
  order; step 2 refuses `SO:coordinate`. Results from before 24 September 2026
  are biased for this reason.
- **Keep the extension check in the step-2 template.** It loads Telescope's C
  extension in the job's first second, so a broken env fails at once.
- **Memory tied to cpus.** If your partition sets `MaxMemPerCPU`, more memory is
  billed as more cpus. Set `max_mem_per_cpu_mb` and `submit.py` sizes step 2
  within it.
- **`telescope assign --ncpu 1`.** Multi-cpu mode is broken; parallelism is
  several samples at once.
- **Manifest numbers are permanent.** Never renumber a project with
  submitted jobs; use `--append`.

## Reference

| item | value |
|------|-------|
| cluster settings | `~/.config/telescope-pipeline/site.json` |
| conda env | `telescope_profiling_pipeline` (Python 3.6.10, telescope-ngs `4cf1859`, bowtie2 2.5.4, samtools 1.9) |
| bowtie2 index | `Indexes/gencode.v39_bowtie2/human` (chr1–22, X, Y, M only) |
| HERV/LINE annotation | `REF/HG38_HERV_LINE_all_families_telescope_ann.gtf` (28,513 loci; 765 on excluded scaffolds are always zero) |
| strandedness refs | `REF/gencode.v39.annotation.gtf`, `REF/gencode.v39.transcripts.fa` |
| scripts | `skills/telescope/scripts/` |
| templates | `skills/telescope/templates/step{1,2}.sh.tmpl` |
| Claude's version of this file | `skills/telescope/SKILL.md` |
