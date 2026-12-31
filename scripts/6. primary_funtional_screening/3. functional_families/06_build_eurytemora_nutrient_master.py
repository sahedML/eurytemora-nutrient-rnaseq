#!/usr/bin/env python3
"""Integrate Eurytemora nutrient BLAST annotations, functional families, and DGE.
Run from 3. functional_families. Requires pandas.
Run: python 06_build_eurytemora_nutrient_master.py
Automatically loads three nutrient phosphorus contrasts from ../1. protein_prediction.
"""
from pathlib import Path
import argparse, re
import pandas as pd

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--dge-dir', type=Path, default=ROOT.parent / '1. protein_prediction', help='Directory containing the three original DGE results')
args = parser.parse_args()

SOURCE = ROOT / '02_Eurytemora_nutrient_master_functional_annotation.csv'
FAMILY = ROOT / '04_Eurytemora_nutrient_transcript_family_master.csv'
OUT_A = ROOT / '06_Eurytemora_Nutrient_Unique_Transcript_Annotation_Master.csv'
OUT_D = ROOT / '07_Eurytemora_Nutrient_Complete_DGE_Master.csv'
OUT_Q = ROOT / '08_Eurytemora_Nutrient_Master_QC.txt'

def read_csv(path):
    if not path.exists(): raise FileNotFoundError(f'Missing: {path}')
    return pd.read_csv(path, sep=None, engine='python', low_memory=False) if path.suffix.lower() == '.tsv' else pd.read_csv(path, low_memory=False)

def pick(df, alternatives, required=False):
    names = {c.lower().strip(): c for c in df.columns}
    for name in alternatives:
        if name.lower() in names: return names[name.lower()]
    if required: raise ValueError(f'Expected one of {alternatives}; available columns: {list(df.columns)}')
    return None

def values(s):
    return '; '.join(sorted({str(x).strip() for x in s.dropna() if str(x).strip()}))

def gene_symbol(desc):
    m = re.search(r'\bGN=([^\s;]+)', str(desc))
    return m.group(1) if m else pd.NA

ann0 = read_csv(SOURCE)
tid = pick(ann0, ['gene_id', 'transcript_id', 'transcript', 'target_id', 'query_transcript_id'], required=True)
ann0 = ann0.rename(columns={tid:'transcript_id'})
ann0 = ann0.dropna(subset=['transcript_id']).copy()
ann0['transcript_id'] = ann0['transcript_id'].astype(str).str.strip()

# Preserve all input annotations, but do not infer symbols from free-text protein names.
symbol_col = pick(ann0, ['swissprot_uniprot_gene_name', 'copepoda_uniprot_gene_name', 'gene_symbol', 'uniprot_gene_name', 'swissprot_gene_symbol', 'gene_name'])
desc_col = pick(ann0, ['swissprot_description', 'preferred_description', 'protein_description'])
protein_col = pick(ann0, ['swissprot_protein_name', 'copepoda_protein_name', 'selected_protein_name', 'protein_name', 'preferred_description', 'swissprot_description'])
protein_id_col = pick(ann0, ['protein_id', 'query_id', 'query', 'qseqid'])
swiss_col = pick(ann0, ['swissprot_sseqid', 'swissprot_uniprot_accession', 'swissprot_id', 'swissprot_accession', 'uniprot_id'])
cope_col = pick(ann0, ['copepoda_sseqid', 'copepoda_uniprot_accession', 'copepoda_id', 'copepoda_accession'])
evalue_col = pick(ann0, ['swissprot_evalue', 'evalue', 'best_evalue'])
bit_col = pick(ann0, ['swissprot_bitscore', 'bitscore', 'best_bitscore'])

ann0['_symbol'] = ann0[symbol_col].astype('string').str.strip() if symbol_col else pd.Series(pd.NA, index=ann0.index, dtype='string')
if desc_col:
    ann0['_symbol'] = ann0['_symbol'].replace('', pd.NA).fillna(ann0[desc_col].map(gene_symbol))
ann0['_name'] = ann0[protein_col] if protein_col else pd.NA
ann0['_protein'] = ann0[protein_id_col] if protein_id_col else pd.NA
ann0['_swiss'] = ann0[swiss_col] if swiss_col else pd.NA
ann0['_cope'] = ann0[cope_col] if cope_col else pd.NA
ann0['_eval'] = pd.to_numeric(ann0[evalue_col], errors='coerce') if evalue_col else float('nan')
ann0['_bits'] = pd.to_numeric(ann0[bit_col], errors='coerce') if bit_col else float('nan')
ann0['_has_symbol'] = ann0['_symbol'].notna().astype(int)
ann0['_has_name'] = ann0['_name'].notna().astype(int)
ann0 = ann0.sort_values(['transcript_id','_has_symbol','_has_name','_eval','_bits'], ascending=[True,False,False,True,False], na_position='last',kind='stable')
rep = ann0.drop_duplicates('transcript_id')
summary = ann0.groupby('transcript_id', sort=False).agg(
    annotation_rows=('transcript_id','size'),
    candidate_symbol_count=('_symbol', lambda s: s.dropna().nunique()),
    all_candidate_gene_symbols=('_symbol', values),
    all_candidate_protein_names=('_name', values),
    predicted_protein_count=('_protein', lambda s: s.dropna().nunique()),
).reset_index()
selected = rep[['transcript_id','_symbol','_name','_protein','_swiss','_cope']].rename(columns={
    '_symbol':'candidate_gene_symbol','_name':'representative_protein_name',
    '_protein':'representative_protein_id','_swiss':'representative_swissprot_id',
    '_cope':'representative_copepoda_id'})
master = summary.merge(selected, on='transcript_id',validate='one_to_one')
master['gene_symbol_conflict'] = master['candidate_symbol_count'] > 1
master.loc[master['gene_symbol_conflict'],'candidate_gene_symbol'] = pd.NA
master['gene_symbol_status'] = 'No candidate symbol'
master.loc[master['candidate_symbol_count']==1,'gene_symbol_status'] = 'Single homolog-based candidate'
master.loc[master['gene_symbol_conflict'],'gene_symbol_status'] = 'Conflicting candidate symbols'
master['putative_assembly_group'] = master['transcript_id'].str.extract(r'_g(\d+)_i\d+$')[0].map(lambda x: 'g'+x if pd.notna(x) else pd.NA)

fam = read_csv(FAMILY)
fid = pick(fam, ['gene_id', 'transcript_id'], required=True)
fam = fam.rename(columns={fid:'transcript_id'})
if fam.transcript_id.duplicated().any():
    # Family summaries may contain multiple rows per gene (e.g., per comparison).
    # Combine only stable family assignments; never merge comparison-level statistics here.
    family_fields = [c for c in ['functional_families', 'family_count', 'proteins_with_families', 'protein_count', 'family_classification'] if c in fam]
    agg = {c: (values if c in ['functional_families', 'family_classification'] else 'max') for c in family_fields}
    for c in family_fields:
        if c not in ['functional_families', 'family_classification']:
            fam[c] = pd.to_numeric(fam[c], errors='coerce')
    fam = fam.groupby('transcript_id', as_index=False).agg(agg) if agg else fam[['transcript_id']].drop_duplicates()
family_cols = ['transcript_id']+[c for c in ['functional_families','family_count','proteins_with_families','protein_count','family_classification'] if c in fam and c not in master]
master = master.merge(fam[family_cols], on='transcript_id',how='outer',validate='one_to_one')
master = master.sort_values('transcript_id').reset_index(drop=True)
master.insert(0, 'gene_id', master['transcript_id'])
master.to_csv(OUT_A,index=False)

report = ['Eurytemora nutrient master integration',
          f'Input annotation: {SOURCE.name}',f'Input families: {FAMILY.name}',
          f'Unique transcripts in combined annotation: {master.transcript_id.nunique():,}',
          f'Conflicting candidate symbols: {int(master.gene_symbol_conflict.fillna(False).sum()):,}',
          f'Single candidate symbols: {int((master.candidate_symbol_count==1).sum()):,}',
          'Candidate gene symbols are homolog annotations, not verified unique biological genes.',
          'Multiple proteins per transcript are not treated as independent DGE units.',
          'Assembly group identifiers are not used to collapse transcripts.']

DGE_FILES = [
    ('High_P_vs_Control', '1. Eurytemora_High_P_vs_Control_results.csv'),
    ('Moderate_P_vs_Control', '2. Eurytemora_Moderate_P_vs_Control_results.csv'),
    ('High_P_vs_Moderate_P', '3. Eurytemora_High_P_vs_Moderate_P_results.csv'),
]
all_dge = []
for contrast, filename in DGE_FILES:
    path = args.dge_dir.expanduser() / filename
    d = read_csv(path)
    dcol = pick(d, ['gene_id', 'transcript_id', 'Geneid', 'Unnamed: 0'], required=True)
    d = d.rename(columns={dcol:'transcript_id'})
    required = ['log2FoldChange','pvalue','padj']
    missing = [x for x in required if x not in d]
    if missing: raise ValueError(f'{filename} missing columns {missing}; found {list(d.columns)}')
    if d.transcript_id.isna().any(): raise ValueError(f'{filename} has missing IDs')
    d['transcript_id'] = d['transcript_id'].astype(str).str.strip()
    if d.transcript_id.duplicated().any(): raise ValueError(f'{filename} has duplicated IDs')
    for c in required: d[c] = pd.to_numeric(d[c],errors='coerce')
    d['contrast'] = contrast
    # gene_id is added after annotation merge to avoid duplicate merge columns
    d['regulation'] = 'Not significant'
    d.loc[d.padj.isna(),'regulation'] = 'FDR unavailable'
    d.loc[(d.padj < .05) & (d.log2FoldChange > 0),'regulation'] = 'Upregulated'
    d.loc[(d.padj < .05) & (d.log2FoldChange < 0),'regulation'] = 'Downregulated'
    d.loc[(d.padj < .05) & (d.log2FoldChange == 0),'regulation'] = 'Significant, zero LFC'
    merged = d.merge(master,on='transcript_id',how='left',validate='many_to_one',indicator=True)
    unannotated = int((merged['_merge']=='left_only').sum())
    merged = merged.drop(columns='_merge')
    all_dge.append(merged)
    report.extend([f'\nContrast: {contrast}', f'Source: {path}',
        f'DGE rows: {len(d):,}',
        f'Significant (padj < 0.05): {int((d.padj < .05).sum()):,}',
        f'Upregulated: {int((d.regulation=="Upregulated").sum()):,}',
        f'Downregulated: {int((d.regulation=="Downregulated").sum()):,}',
        f'Missing padj: {int(d.padj.isna().sum()):,}',
        f'DGE IDs without annotation/family match: {unannotated:,}'])
combined = pd.concat(all_dge, ignore_index=True)
combined.to_csv(OUT_D,index=False)
report.extend([f'\nTotal transcript-contrast rows: {len(combined):,}',
    f'Unique DGE IDs across contrasts: {combined.transcript_id.nunique():,}',
    f'DGE output: {OUT_D.name}', f'Annotation output: {OUT_A.name}',
    'Contrast direction follows file names; verify positive log2FC against original DGE code.',
    'Existing functional family annotations may omit the third contrast; family assignments are merged by transcript ID only.'])
OUT_Q.write_text('\n'.join(report)+'\n')
print('\n'.join(report))
