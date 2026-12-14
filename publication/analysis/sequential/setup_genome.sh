#!/bin/bash
# Runs on GenomeDK. Copy this whole folder to the cluster and run: bash setup_genome.sh
# 1. finds the Slurm account, 2. picks a work folder with enough space,
# 3. creates a conda environment with R + CmdStan (first time only),
# 4. compiles the five Stan models, 5. submits the array job.
set -euo pipefail

SRC=$(cd "$(dirname "$0")" && pwd)   # the folder this script was copied to

# --- Slurm account --------------------------------------------------------------------------
ACCOUNT=${ACCOUNT:-$(sacctmgr show assoc user=$USER format=account -nP | sort -u | head -n 1)}
echo "Slurm accounts available to $USER:"; sacctmgr show assoc user=$USER format=account -nP | sort -u
echo "Using account: $ACCOUNT"

# --- work folder (CmdStan CSVs are large, so prefer project storage over home) -------------
if [ -d "/faststorage/project/$ACCOUNT" ]; then
  WORK=/faststorage/project/$ACCOUNT/rdm_seq
else
  WORK=$HOME/rdm_seq
fi
mkdir -p "$WORK/logs" "$WORK/stan"
cp "$SRC"/fit_seq.R "$SRC"/run_seq.sh "$SRC"/seq_data.rds "$WORK"/
cp "$SRC"/stan/*.stan "$WORK"/stan/
echo "Work folder: $WORK"

# --- conda environment -------------------------------------------------------------------------
if ! command -v conda >/dev/null 2>&1; then
  if [ -f "$HOME/miniforge3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniforge3/etc/profile.d/conda.sh"
  else
    echo "Installing miniforge in ~/miniforge3"
    curl -sL -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
    source "$HOME/miniforge3/etc/profile.d/conda.sh"
  fi
else
  source "$(conda info --base)/etc/profile.d/conda.sh"
fi

if ! conda env list | grep -q "^rdm_seq "; then
  echo "Creating conda environment rdm_seq"
  conda create -y -n rdm_seq -c conda-forge r-base=4.4 cmdstan \
    r-posterior r-logspline r-jsonlite r-processx r-r6 r-data.table r-checkmate r-withr r-remotes
fi
conda activate rdm_seq

Rscript -e 'if (!requireNamespace("cmdstanr", quietly = TRUE))
  install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", "https://cloud.r-project.org"))'

# --- compile once, so the array tasks do not compile at the same time -------------------------
cd "$WORK"
Rscript -e 'library(cmdstanr); set_cmdstan_path(Sys.getenv("CMDSTAN"));
  for (f in list.files("stan", "\\.stan$", full.names = TRUE)) cmdstan_model(f, dir = "stan")'

# --- submit ------------------------------------------------------------------------------------
sbatch --account="$ACCOUNT" run_seq.sh
squeue -u "$USER"
