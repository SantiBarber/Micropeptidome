#!/bin/bash
#SBATCH --job-name=STARIDX
#SBATCH --output=logs/STARIDX_%j.out
#SBATCH --error=logs/STARIDX_%j.err
#SBATCH --time=12:00:00
#SBATCH --partition=main
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G

# Builds only the STAR index: targets star_genome_index's own output rather
# than the workflow's `all`. The build itself gets its own SLURM allocation
# (16 cores / 64 GB by default; see threads_star_index and mem_star_index_mb).
set -euo pipefail
mkdir -p logs

source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate snakemake

CONFIG="config/star_index_rebuild.yaml"
TARGET="/storage/scratch01/groups/md/microproteins/Microproteins_pipeline/references/star_index_gencode_v38_sjdb99/SA"

snakemake \
  --configfile "$CONFIG" \
  --use-conda \
  --conda-frontend conda \
  --conda-prefix "$HOME/conda_envs" \
  --slurm \
  -j 4 \
  --rerun-incomplete \
  --latency-wait 60 \
  --printshellcmds \
  "$TARGET"
