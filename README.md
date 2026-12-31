# Eurytemora nutrient RNA-seq

Eurytemora transcriptomes from the nutrient experiment. Includes expression analysis, annotation and screening for phosphorus-related proteins.

## Using these scripts

Data and external reference files are excluded. Check input paths, software dependencies and computing environment in each script before running it. The list below is a file index and does not specify execution order.

## Scripts

- `scripts/2. trimming/run_trimming.sh`
- `scripts/3. de_novo_assembly/assembly/scripts/01_rnaspades.sh`
- `scripts/3. de_novo_assembly/quality_control/scripts/01_busco.sh`
- `scripts/3. de_novo_assembly/quality_control/scripts/02_rnaquast.sh`
- `scripts/4. salmon/matrices/4. rename_salmon_counts.py`
- `scripts/4. salmon/scripts/01_salmon_index.sh`
- `scripts/4. salmon/scripts/02_salmon_quant.sh`
- `scripts/4. salmon/scripts/03_salmon_matrices.py`
- `scripts/5. DGE/3. DGE_eurytemora.py`
- `scripts/6. primary_funtional_screening/1. protein_prediction/5. extract_DGE_transcripts.py`
- `scripts/6. primary_funtional_screening/2. blast_annotation/04_run_eurytemora_blastp.sh`
- `scripts/6. primary_funtional_screening/2. blast_annotation/07_select_best_blast_hits.py`
- `scripts/6. primary_funtional_screening/2. blast_annotation/08_annotate_blast_descriptions.py`
- `scripts/6. primary_funtional_screening/3. functional_families/01_create_master_annotation.py`
- `scripts/6. primary_funtional_screening/3. functional_families/03_create_functional_families.py`
- `scripts/6. primary_funtional_screening/3. functional_families/06_build_eurytemora_nutrient_master.py`
- `scripts/7. find_P_demanding_proteins/2. screen_phosphorus_related_proteins.py`
- `scripts/heatmap/4. build_Eurytemora_nutrient_heatmap.py`
