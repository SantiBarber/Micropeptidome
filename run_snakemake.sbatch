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

# A cohort config is required. config/general_config.yaml holds everything
# shared between cohorts and is loaded by the Snakefile itself, so it is not
# passed here.
CONFIG="${1:-}"
if [[ -z "$CONFIG" ]]; then
  echo "usage: sbatch run_snakemake.sbatch config/<Cohort>.yaml" >&2
  echo "available:" >&2
  ls config/*.yaml | grep -v general_config >&2
  exit 2
fi
if [[ ! -f "$CONFIG" ]]; then
  echo "No such config: $CONFIG" >&2
  exit 2
fi
shift
# Anything after the config is passed straight to snakemake, for the
# occasional one-off: --rerun-triggers mtime, --until <rule>, a target.
EXTRA=("$@")
echo "Using cohort config: $CONFIG"
if [[ ${#EXTRA[@]} -gt 0 ]]; then
  echo "Extra snakemake args: ${EXTRA[*]}"
fi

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
  --printshellcmds \
  "${EXTRA[@]}"
