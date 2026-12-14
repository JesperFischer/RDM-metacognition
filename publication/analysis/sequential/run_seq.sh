#!/bin/bash
# Slurm array job: one task per (prior width, number of participants).
# 5 priors x 8 sample sizes = 40 tasks. Submit from the folder with fit_seq.R, seq_data.rds and stan/:
#   sbatch --account=<project> run_seq.sh
#SBATCH --job-name=rdm_seq
#SBATCH --array=0-39
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%a.out

priors=(standard wide narrow supernarrow superdupernarrow)
ns=(15 20 25 30 35 40 45 50)

prior=${priors[$((SLURM_ARRAY_TASK_ID / 8))]}
n=${ns[$((SLURM_ARRAY_TASK_ID % 8))]}

if command -v conda >/dev/null 2>&1; then source "$(conda info --base)/etc/profile.d/conda.sh"; else source ~/miniforge3/etc/profile.d/conda.sh; fi
conda activate rdm_seq

Rscript fit_seq.R "$prior" "$n"
