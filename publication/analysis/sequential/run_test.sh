#!/bin/bash
# Slurm job: fit an alternative model to all 50 participants (fit_test.R) and compute PSIS-LOO.
# Submit from the folder with fit_test.R, seq_data.rds and stan/:
#   sbatch --account=<project> run_test.sh test
#SBATCH --job-name=rdm_test
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=96:00:00
#SBATCH --output=logs/%x_%j.out

if command -v conda >/dev/null 2>&1; then source "$(conda info --base)/etc/profile.d/conda.sh"; else source ~/miniforge3/etc/profile.d/conda.sh; fi
conda activate rdm_seq

Rscript fit_test.R "${1:-test}"
