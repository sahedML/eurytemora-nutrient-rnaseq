#!/bin/bash
#SBATCH --job-name=eury_blast
#SBATCH --partition=std
#SBATCH --cpus-per-task=96
#SBATCH --time=12:00:00
#SBATCH --output=blastp_%A_%a.out
#SBATCH --error=blastp_%A_%a.err
#SBATCH --array=1-2

set -euo pipefail

# Activate existing BLAST environment
source /beegfs/u/bbd8579/software/miniforge3/etc/profile.d/conda.sh
conda activate cyclops_blast

# Work in the submission directory
cd "$SLURM_SUBMIT_DIR"

QUERY="7. eurytemora_DGE_transcripts.transdecoder.pep"

if [[ "$SLURM_ARRAY_TASK_ID" == "1" ]]; then
    DB="./swissprot"
    OUTPUT="01_Eurytemora_swissprot.tsv"
    LABEL="Swiss-Prot"
else
    DB="./copepoda_uniprot"
    OUTPUT="02_Eurytemora_copepoda.tsv"
    LABEL="Copepoda"
fi

echo "Database: $LABEL"
echo "Input: $QUERY"
echo "Output: $OUTPUT"
echo "Started: $(date)"

blastp \
    -query "$QUERY" \
    -db "$DB" \
    -evalue 1e-5 \
    -max_target_seqs 10 \
    -num_threads "$SLURM_CPUS_PER_TASK" \
    -outfmt "6 qseqid sseqid pident length evalue bitscore" \
    -out "$OUTPUT"

echo "Finished: $(date)"
echo "BLAST hit rows: $(wc -l < "$OUTPUT")"
