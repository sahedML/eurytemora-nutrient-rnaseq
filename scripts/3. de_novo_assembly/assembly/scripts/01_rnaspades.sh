#!/bin/bash
#SBATCH --job-name=eury_nutrient_spades
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --cpus-per-task=192
#SBATCH --time=12:00:00
#SBATCH --output=assembly/logs/rnaspades_%j.out
#SBATCH --error=assembly/logs/rnaspades_%j.err

set -euo pipefail

PROJECT=/beegfs/u/bbd8579/eurytemora_nutrient_denovo
cd "$PROJECT"

# Activate the existing SPAdes environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate spades_env

echo "=== rnaSPAdes version ==="
rnaspades.py --version

echo "=== Assembly started ==="
date

rnaspades.py \
    -1 pooled_reads/Euryt13_Euryt9_R1.trim.fastq.gz \
    -2 pooled_reads/Euryt13_Euryt9_R2.trim.fastq.gz \
    -t "$SLURM_CPUS_PER_TASK" \
    -m 300 \
    -o assembly/spades_out

echo "=== Assembly finished ==="
date
