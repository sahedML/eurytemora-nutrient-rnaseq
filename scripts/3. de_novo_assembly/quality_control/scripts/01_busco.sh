#!/bin/bash
#SBATCH --job-name=eury_nutrient_busco
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/quality_control/logs/busco_%j.out
#SBATCH --error=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/quality_control/logs/busco_%j.err

set -euo pipefail

BASE="/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo"

BUSCO="/beegfs/u/bbd8579/software/envs/busco6_env/bin/busco"

FASTA="$BASE/assembly/spades_out/transcripts.fasta"

OUT="$BASE/quality_control/busco"

"$BUSCO" \
    -i "$FASTA" \
    -l crustacea_odb12.2 \
    -o eurytemora_nutrient_busco \
    --out_path "$OUT" \
    -m transcriptome \
    -c "$SLURM_CPUS_PER_TASK"

echo "BUSCO analysis finished."
