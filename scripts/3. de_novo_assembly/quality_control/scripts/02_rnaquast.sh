#!/bin/bash
#SBATCH --job-name=eury_nutrient_rnaquast
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --output=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/quality_control/logs/rnaquast_%j.out
#SBATCH --error=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/quality_control/logs/rnaquast_%j.err

set -euo pipefail

BASE="/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo"

RNAQUAST="/beegfs/u/bbd8579/software/envs/rnaquast_env/bin/rnaQUAST.py"

FASTA="$BASE/assembly/spades_out/transcripts.fasta"

OUT="$BASE/quality_control/rnaquast"

test -s "$FASTA" || {
    echo "ERROR: Input FASTA missing or empty"
    exit 1
}

"$RNAQUAST" \
    --transcripts "$FASTA" \
    --output_dir "$OUT" \
    --threads "$SLURM_CPUS_PER_TASK"

echo "rnaQUAST analysis finished."
