#!/bin/bash
#SBATCH --job-name=TARGET_TE
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --array=0-3
#SBATCH --output=TARGET_TE_%A_%a.log
# Full-cohort analysis (tasks 0, 1) and the same analysis on stranded libraries only (tasks 2, 3).
# No sample is subsampled in either. Submit from the project folder, or set TARGET_TE_BASE:
#   sbatch --account=<account> scripts/run_full_cohort.sbatch
# When all four tasks have finished, run 03 to 06 (see README.md).
module load gcc/12.3.0 R/4.4.0
export TARGET_TE_BASE=${TARGET_TE_BASE:-$SLURM_SUBMIT_DIR}
S=${TARGET_TE_SCRIPTS:-$TARGET_TE_BASE/scripts}
CLASSES=(HERV LINE HERV LINE)
ROOTS=(TARGET_Analysis TARGET_Analysis TARGET_Analysis_stranded TARGET_Analysis_stranded)
STR=(0 0 1 1)
i=$SLURM_ARRAY_TASK_ID
Rscript $S/01_pipeline.R ${CLASSES[$i]} ${ROOTS[$i]} ${STR[$i]} && Rscript $S/02_figures.R ${CLASSES[$i]} ${ROOTS[$i]} ${STR[$i]}
