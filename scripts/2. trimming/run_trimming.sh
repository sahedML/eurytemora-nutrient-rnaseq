
#!/usr/bin/env bash
#SBATCH --job-name=fastp_strict
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --array=1-7%7
#SBATCH --output=/beegfs/u/bbd8579/bioinformatics_2/logs/fastp/%A_%a.out
#SBATCH --error=/beegfs/u/bbd8579/bioinformatics_2/logs/fastp/%A_%a.err

set -euo pipefail

source ~/.bashrc
conda activate bioinfo

BASE="/beegfs/u/bbd8579/bioinformatics_2"
RAW="$BASE/raw_eurytemora"
TRIM="$BASE/trimmed_strict"
LOGDIR="$BASE/logs/fastp"
REP="$BASE/reports/fastp_strict"

mkdir -p "$TRIM" "$LOGDIR" "$REP"

mapfile -t SAMPLES < <(
    for r1 in "$RAW"/*_R1_001.fastq.gz; do
        [[ -e "$r1" ]] || continue
        s=$(basename "$r1" _R1_001.fastq.gz)
        r2="$RAW/${s}_R2_001.fastq.gz"
        [[ -f "$r2" ]] && echo "$s"
    done | sort
)

N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || {
    echo "No valid paired samples found"
    exit 1
}

TASK_ID="${SLURM_ARRAY_TASK_ID:-1}"
IDX=$((TASK_ID - 1))

[[ "$IDX" -ge 0 && "$IDX" -lt "$N" ]] || exit 1

sample="${SAMPLES[$IDX]}"

R1="$RAW/${sample}_R1_001.fastq.gz"
R2="$RAW/${sample}_R2_001.fastq.gz"

OUT1="$TRIM/${sample}_R1_001.fastq.gz"
OUT2="$TRIM/${sample}_R2_001.fastq.gz"

HTML="$REP/${sample}.fastp.html"
JSON="$REP/${sample}.fastp.json"

fastp \
  -i "$R1" \
  -I "$R2" \
  -o "$OUT1" \
  -O "$OUT2" \
  --detect_adapter_for_pe \
  --cut_front \
  --cut_tail \
  --cut_right \
  --cut_window_size 4 \
  --cut_mean_quality 25 \
  --trim_front1 5 \
  --trim_front2 5 \
  --trim_tail1 5 \
  --trim_tail2 5 \
  --qualified_quality_phred 25 \
  --unqualified_percent_limit 20 \
  --n_base_limit 3 \
  --length_required 50 \
  --low_complexity_filter \
  --complexity_threshold 30 \
  --thread "$SLURM_CPUS_PER_TASK" \
  --html "$HTML" \
  --json "$JSON"

echo "Finished fastp strict: $sample"

