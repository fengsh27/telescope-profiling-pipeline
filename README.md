# telescope-profiling-pipeline

Quantifies HERV and LINE-1 expression at individual loci from paired-end
RNA-seq, with [Telescope](https://github.com/mlbendall/telescope), on any Slurm
cluster. Input is paired FASTQ or aligned BAM.

```
FASTQ pair ─┐
            ├─► step 1: trim, align ──► tmp_<N>/<sample>.bam ──► step 2: Telescope ──► <sample>-TE_counts.tsv
BAM ────────┘   (Trim Galore,           <sample>.stranded_mode   (--stranded_mode
                 bowtie2 -k 100)                                   set per sample)
```

Samples are processed in *manifests* of four. Each manifest gets one step-1 job
and one step-2 job. The library strandedness of every sample is measured first
and passed to Telescope.

There are two ways to run it, and both use the same scripts:

- [**With the Claude Code skill**](#use-with-the-claude-code-skill): describe what you want, and Claude runs the scripts.
- [**By hand**](#use-by-hand): run the commands yourself. No AI tool is needed.

## Your data and the AI assistant

**The skill does not give Claude your sequencing data.** Claude's job is to run
the pipeline scripts. The scripts and Slurm jobs read the data on your cluster,
and they send nothing to an outside service.

| Claude sees | Claude is instructed not to open, and the scripts do not show it |
|---|---|
| Your config, including its paths | Reads and alignments (FASTQ, BAM) |
| Totals, such as "90 RF, 10 unstranded" | Count tables and per-sample results |
| Manifest numbers, job IDs and job states | Sample names and input file names |
| Filtered error messages and logs | Raw logs, manifests and `qc/` tables |

How this is done:

1. **Instructions.** `SKILL.md` tells Claude never to open, copy, change or
   delete data files, and to use only the scripts' output.
2. **Filtered output.** When a script runs under Claude Code, it replaces sample
   names, input file names, read names and sequences with `[sample]`, `[read]`
   and `[sequence]`. Per-sample tables are not printed. The files on disk stay
   complete.
3. **Permission rules (recommended).** Copy
   [`claude-settings.example.json`](skills/telescope/claude-settings.example.json)
   into your project so that Claude Code refuses to open data files.

**These are safeguards, not a guarantee.** They cannot stop a program that opens
a file by itself, sample names shorter than four characters are not hidden, and
anything you paste into the chat is sent to the AI provider. For
controlled-access data (such as dbGaP or EGA), check that your data use agreement
allows an AI assistant on the system that holds the data. If it does not, run the
pipeline by hand.

The input files are never modified. With `done_marker` set, step 2 creates a
marker file for each finished sample. Other tools may use it to delete inputs, so
leave it empty unless you want that.

## Requirements

- A Slurm cluster, and conda (on `PATH` or as an environment module)
- About 75–230 GB of scratch space per step-1 job
- Paired-end human RNA-seq
- Reference files, in two directories of your choice:

| File | Used for |
|---|---|
| `<index_dir>/gencode.v39_bowtie2/human.*.bt2` | bowtie2 index the reads are aligned to |
| `<ref_dir>/HG38_HERV_LINE_all_families_telescope_ann.gtf` | HERV and LINE-1 annotation for Telescope (28,513 loci) |
| `<ref_dir>/gencode.v39.annotation.gtf` | Strandedness check |
| `<ref_dir>/gencode.v39.transcripts.fa` | Strandedness check for FASTQ input |
| `<ref_dir>/GRCh38.p13.genome.chr.fa` | Passed to the pipeline but not read; needed to build the index |

The genome, gene annotation and transcripts come from
[GENCODE release 39](https://www.gencodegenes.org/human/release_39.html). The
index holds only the 25 primary chromosomes (chr1–22, X, Y, M), so 765 annotated
loci that lie only on other sequences always have zero counts. To build it from
a FASTA file of those chromosomes:

```bash
mkdir -p <index_dir>/gencode.v39_bowtie2
bowtie2-build --threads 16 GRCh38.p13.genome.chr.fa <index_dir>/gencode.v39_bowtie2/human
```

Other file names can be set in the config (`herv_gtf`, `gtf`, `transcript`,
`genome`, `bowtie2_idx`).

## Set up

You do this once per cluster, whichever way you run the pipeline.

```bash
git clone https://github.com/fengsh27/telescope-profiling-pipeline.git
cd telescope-profiling-pipeline
mkdir -p ~/.config/telescope-pipeline
cp skills/telescope/site.example.json ~/.config/telescope-pipeline/site.json
```

Edit `site.json`. It holds what is specific to your cluster and stays outside
the repository. Leave a key empty if your cluster does not need it.

| Key | Meaning |
|---|---|
| `account`, `partition` | Slurm account and partition |
| `sbatch_extra` | Other sbatch options, e.g. `["--qos=long"]` |
| `job_scratch` | Scratch directory for jobs, e.g. `"$TMPDIR"`. Empty means `<project>/job_scratch` |
| `conda_module` | Module that provides conda, if any |
| `max_mem_per_cpu_mb`, `max_cpus_per_job` | Your partition's limits, if it ties memory to CPUs |
| `submit_group` | Unix group to submit jobs as, if scratch or quota depends on it |
| `intel_module`, `intel_cmplr_root` | Only if Telescope was compiled with Intel icc |

### Keep private settings out of the repository

Your account, partition, paths and project names belong only in these two files,
both outside the repository:

| File | Holds |
|---|---|
| `~/.config/telescope-pipeline/site.json` | Cluster settings |
| `<project>/telescope.config.json` | Project settings and paths |

If you plan to commit or contribute, turn on the check that blocks private
settings. Do this once in every clone:

```bash
git config core.hooksPath .githooks
python3 .githooks/check_private.py --all    # check all tracked files now
```

Each commit is then stopped if its files or message contain your account, user
name, home directory, or an absolute path under `/home`, `/users`, `/fs` or
`/scratch`. Add anything else that must stay private, such as project names, to
`private_terms` in `site.json`:

```json
"private_terms": ["MYPROJECT", "mypartition"]
```

`.gitignore` also excludes site and project configs, tokens, logs, notebooks and
sequencing data. In documents and examples, write `/path/to/...` and `MYPROJECT`.
The check only knows the values you list and does not look at your Git author
name and email, so still review what you push.

## Use with the Claude Code skill

**1. Install the skill**, from the repository directory:

```bash
mkdir -p ~/.claude/skills
ln -s "$PWD/skills/telescope" ~/.claude/skills/telescope
```

**2. Create a project directory** with the permission rules, and start Claude
Code there. The rules for `output/`, `logs/`, `qc/` and `manifests/` apply to the
directory Claude is started in.

```bash
mkdir -p /path/to/projects/MYPROJECT/.claude
cp skills/telescope/claude-settings.example.json /path/to/projects/MYPROJECT/.claude/settings.json
cd /path/to/projects/MYPROJECT
claude
```

If the project already has a `.claude/settings.json`, add the `deny` rules to it
instead of overwriting it. Type `/permissions` in Claude Code to check them.

**3. Ask for what you need.** Type `/telescope`, or describe the task:

| You can ask | What happens |
|---|---|
| "Set up a project for the BAMs listed in /path/to/files.tsv" | Writes the config and checks the conda environment |
| "Check the strandedness" | Measures it and reports the totals |
| "Build the manifests and job scripts" | Creates them and reports the manifest numbers |
| "Submit step 1 for manifests 0–19" | Checks everything, then submits only those |
| "How are the jobs?" | Reports job states and finished totals |
| "Why did manifest 12 fail?" | Reads the filtered log and suggests a fix |

Claude submits jobs only when you ask, and only the manifests you name.

## Use by hand

These are the main commands. [`RUNBOOK.md`](RUNBOOK.md) explains each step, its
options and what to do when a job fails.

```bash
REPO=/path/to/telescope-profiling-pipeline
PROJ=/path/to/projects/MYPROJECT
S=$REPO/skills/telescope/scripts

# 0. Project: config, a snapshot of the code, conda environment
mkdir -p $PROJ && cd $PROJ
cp $REPO/skills/telescope/config.example.json telescope.config.json   # then edit it
cp -r $REPO/code $PROJ/code
git -C $REPO rev-parse --short HEAD > $PROJ/code/SNAPSHOT_OF
python $S/setup_env.py                      # creates the environment if missing (10-30 min)
conda activate telescope_profiling_pipeline

# 1. FASTQ input only: check that the files are complete
python $S/check_fastq.py --slurm --submit   # when it has finished: check_fastq.py --merge

# 2. Measure strandedness, then read the report
python $S/check_strandedness.py -j 8        # large FASTQ cohorts: --slurm --submit, then --merge

# 3-4. Manifests and job scripts
python $S/make_manifests.py
python $S/make_jobs.py --step both

# 5. Align
python $S/submit.py --step 1 --ids 0-9 --dry-run
python $S/submit.py --step 1 --ids 0-9

# 6. Quantify, once step 1 has finished for those manifests
python $S/submit.py --step 2 --ids 0-9 --dry-run
python $S/submit.py --step 2 --ids 0-9

# Progress and health check
python $S/project_status.py
```

In `telescope.config.json`, set:

| Key | Value |
|---|---|
| `project`, `code_dir` | The project directory and the code snapshot in it |
| `ref_dir`, `index_dir` | Your reference directories |
| `job_prefix` | Short tag for the job names |
| `input_type` | `"fastq"` or `"bam"` |
| `samples_dir` | FASTQ: directory of `<sample>_1.fastq.gz` and `<sample>_2.fastq.gz` |
| `bam_table` | BAM: tab-separated file with the columns `id` and `path` |

Commands read `telescope.config.json` in the current directory; use `--config`
for another file. Keep the code snapshot: jobs read it when they *start*, so
pulling or switching branches in the repository would otherwise change jobs that
are already queued.

## Outputs

Under the project directory:

| Path | Contents |
|---|---|
| `output/TELESCOPE/<sample>/<sample>-TE_counts.tsv` | Counts per locus (loci without any alignment are not listed) |
| `output/TELESCOPE/<sample>/<sample>-run_stats.tsv` | Telescope run statistics |
| `output/BOWTIE/<sample>/<sample>_bowties2.log` | Alignment summary |
| `output/{BOWTIE,TELESCOPE}/logs_<N>.tsv` | Status, timings and stranded mode per manifest |
| `qc/strandedness.tsv`, `qc/fastq_check.tsv` | Strandedness calls and file checks |
| `logs/step{1,2}/` | Slurm logs |

When reading `logs_<N>.tsv` with pandas, use `keep_default_na=False`; otherwise
the stranded mode `None` becomes a missing value.

## Rules that protect the results

- **Telescope always gets an explicit `--stranded_mode`.** Step 2 refuses a sample
  without one.
- **The step-1 BAM is never sorted by coordinate.** Telescope groups alignments of
  a read by consecutive records, so sorting would inflate the counts. Results
  from versions before 24 September 2026 are affected and must not be mixed with
  newer ones.
- **BAM to FASTQ conversion is checked by read counts.** It keeps unmapped reads
  and drops secondary, supplementary and QC-failed records.
- **Manifest numbers are permanent.** Add samples with `make_manifests.py --append`.
- **`telescope assign` runs with one CPU.** Its multi-CPU mode is broken, so
  samples run side by side instead.

## Repository layout

| Path | Contents |
|---|---|
| `code/` | The pipeline that runs inside each job |
| `skills/telescope/scripts/` | Command-line tools for both ways of running |
| `merge/` | Merge per-sample counts into cohort matrices and build the TARGET sample table (see `merge/README.md`) |
| `scripts/` | Analysis and figure scripts of the TARGET Data Descriptor (see `scripts/README.md`) |
| `skills/telescope/templates/` | Slurm job templates |
| `skills/telescope/SKILL.md` | Instructions for Claude |
| `skills/telescope/*.example.json` | Example site, project and permission files |
| `environment.yml` | Pinned conda environment (a link to `skills/telescope/environment.yml`, so the two cannot differ) |
| `.githooks/` | Check that blocks commits containing private settings |
| `RUNBOOK.md` | Detailed manual |
| `requirements.txt` | Package list of the original environment |
| `LICENSE` | MIT licence |

Keep new code compatible with Python 3.6, the version in the pinned environment.

## Credits

Original pipeline code by Rosario Distefano (2022).

## Licence

MIT; see `LICENSE`. Telescope, Bowtie2, samtools and the other tools the
pipeline runs are separate software under their own licences.

## Version

Releases are tagged `vMAJOR.MINOR.PATCH`. v1.0.0 is the version used for the
TARGET HERV / LINE-1 Data Descriptor.
