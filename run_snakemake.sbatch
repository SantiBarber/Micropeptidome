#!/bin/bash
#SBATCH --job-name=MICROPEP
#SBATCH --output=logs/MICROPEP_%j.out
#SBATCH --error=logs/MICROPEP_%j.err
#SBATCH --time=7-00:00:00
#SBATCH --partition=long
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G

# Submits the workflow; the jobs it spawns get their own SLURM allocations.
set -euo pipefail
mkdir -p logs

source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate snakemake

CONFIG="${1:-config.yaml}"
echo "Using config: $CONFIG"

# Snakemake 7.x uses --slurm; 8.x needs --executor slurm plus the
# snakemake-executor-plugin-slurm package.
snakemake \
  --configfile "$CONFIG" \
  --use-conda \
  --conda-frontend conda \
  --conda-prefix "$HOME/conda_envs" \
  --slurm \
  -j 32 \
  --rerun-incomplete \
  --latency-wait 60 \
  --printshellcmds
