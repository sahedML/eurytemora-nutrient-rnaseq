#!/bin/bash
#SBATCH --job-name=eury_nutrient_quant
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --array=0-6%4
#SBATCH --output=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/salmon/logs/quant_%A_%a.out
#SBATCH --error=/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo/salmon/logs/quant_%A_%a.err

set -euo pipefail

BASE="/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo"
SALMON="/beegfs/u/bbd8579/software/envs/bioinfo/bin/salmon"

SAMPLES=(Euryt8 Euryt9 Euryt10 Euryt11 Euryt12 Euryt13 Euryt14)

SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

R1="$BASE/trimmed_reads/${SAMPLE}_R1.trim.fastq.gz"
R2="$BASE/trimmed_reads/${SAMPLE}_R2.trim.fastq.gz"

INDEX="$BASE/salmon/index"
OUT="$BASE/salmon/quant/$SAMPLE"

test -s "$R1"
test -s "$R2"
test -s "$INDEX/info.json"

echo "Sample: $SAMPLE"
echo "Started: $(date)"

"$SALMON" quant \
    -i "$INDEX" \
    -l A \
    -1 "$R1" \
    -2 "$R2" \
    --validateMappings \
    --seqBias \
    --gcBias \
    -p "$SLURM_CPUS_PER_TASK" \
    -o "$OUT"

echo "Completed: $SAMPLE"
echo "Finished: $(date)"
