#!/bin/bash
#SBATCH --job-name=eury_nutrient_index
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=04:00:00
#SBATCH --output=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/salmon/logs/index_%j.out
#SBATCH --error=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/salmon/logs/index_%j.err

set -euo pipefail

BASE="/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo"
SALMON="/beegfs/u/bbd8579/software/envs/bioinfo/bin/salmon"

"$SALMON" index \
  -t "$BASE/assembly/spades_out/transcripts.fasta" \
  -i "$BASE/salmon/index" \
  -k 31 \
  -p "$SLURM_CPUS_PER_TASK"

echo "Salmon index completed."
