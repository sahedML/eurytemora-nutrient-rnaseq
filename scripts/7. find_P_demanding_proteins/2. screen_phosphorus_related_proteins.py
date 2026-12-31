#!/usr/bin/env python3
"""Screen BLAST protein descriptions for candidate phosphorus-related proteins.
Run beside 1. Eurytemora_nutrient_master_functional_annotation.csv.
These are provisional keyword matches, not validated phosphate-demand biomarkers.
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

SOURCE = Path('1. Eurytemora_nutrient_master_functional_annotation.csv')
DIRECT = Path('02_direct_phosphorus_candidates.csv')
BROAD = Path('03_broader_phosphorus_dependent_candidates.csv')
SUMMARY = Path('04_phosphorus_candidate_regulation_summary.csv')
GENES = Path('05_phosphorus_candidate_gene_summary.csv')

# Conservative description-based categories; specific matches take priority.
RULES = [
 ('Direct', 'Inorganic phosphate transport', [r'\bphosphate transporter\b',r'\bsodium[- ]dependent phosphate\b',r'\bsodium[/ -]phosphate cotransport',r'\bphosphate permease\b',r'\bphosphate carrier\b',r'\bphosphate transport protein\b',r'\bphosphate importer\b',r'\bsolute carrier family (?:20|34)\b',r'\bslc(?:20|34)[a-z0-9-]*\b',r'\bpi[t]?[12] phosphate transporter\b']),
 ('Direct', 'Phosphatases / organic phosphate hydrolysis', [r'\balkaline phosphatase\b',r'\bacid phosphatase\b',r'\bphytase\b',r'\bphosphomonoesterase\b',r'\bphosphodiesterase\b',r'\bnucleotidase\b',r'\bphosphate[- ]releasing enzyme\b']),
 ('Direct', 'Polyphosphate turnover', [r'\bpolyphosphate kinase\b',r'\bexopolyphosphatase\b',r'\bpolyphosphate phosphatase\b',r'\bpolyphosphate metabolism\b']),
 ('Broader', 'Phospholipid metabolism', [r'\bphospholipase\b',r'\bphosphatidyl(?:choline|ethanolamine|inositol|serine|glycerol)\b',r'\bphospholipid\b',r'\bcdp[- ]diacylglycerol\b']),
 ('Broader', 'Nucleotide and phosphate transfer', [r'\bnucleoside diphosphate kinase\b',r'\badenylate kinase\b',r'\bguanylate kinase\b',r'\bnucleotide kinase\b',r'\bribonucleotide reductase\b']),
 ('Broader', 'Inositol phosphate signaling', [r'\binositol (?:poly)?phosphate\b',r'\bphosphoinositide\b',r'\bphosphatidylinositol (?:3|4|5)[- ]kinase\b']),
 ('Broader', 'ATP synthesis and phosphate-dependent energy metabolism', [r'\batp synthase\b',r'\bf[- ]?type atpase\b',r'\bv[- ]?type atpase\b',r'\bpyrophosphatase\b']),
]
COMPILED = [(tier, cat, [re.compile(p, re.I) for p in pats]) for tier, cat, pats in RULES]
FIELDS = ['gene_id','comparison','protein_id','candidate_tier','candidate_category','matched_database','swissprot_protein_name','copepoda_protein_name','swissprot_uniprot_accession','copepoda_uniprot_accession','swissprot_pident','swissprot_evalue','swissprot_bitscore','copepoda_pident','copepoda_evalue','copepoda_bitscore','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj','significant','regulation']

def classify(description):
    if not description or re.search(r'\b(?:uncharacterized|hypothetical|unknown protein)\b', description, re.I):
        return set()
    return {(tier, cat) for tier,cat,patterns in COMPILED if any(p.search(description) for p in patterns)}

def number(s):
    try: return float(s)
    except (ValueError, TypeError): return None

def main():
    if not SOURCE.is_file(): raise SystemExit(f'Missing input: {SOURCE}')
    summary = defaultdict(lambda: {'genes':set(),'up':set(),'down':set(),'not_significant':set(),'missing_padj':set()})
    gene_info = defaultdict(lambda: {'proteins':set(),'categories':set(),'tiers':set(),'names':set(),'fc':None,'padj':None})
    counts = defaultdict(int)
    with SOURCE.open(newline='', encoding='utf-8-sig') as fin, DIRECT.open('w',newline='') as fd, BROAD.open('w',newline='') as fb:
        reader=csv.DictReader(fin)
        required={'gene_id','comparison','protein_id','swissprot_protein_name','copepoda_protein_name','log2FoldChange','padj'}
        if not required.issubset(reader.fieldnames or []): raise SystemExit('Missing required columns: '+str(required-set(reader.fieldnames or [])))
        writers={'Direct':csv.DictWriter(fd,fieldnames=FIELDS),'Broader':csv.DictWriter(fb,fieldnames=FIELDS)}
        for w in writers.values(): w.writeheader()
        for row in reader:
            matches = defaultdict(set)
            for db in ('swissprot','copepoda'):
                for tier,cat in classify(row.get(db+'_protein_name','')):
                    matches[(tier,cat)].add(db)
            if not matches: continue
            key=(row['comparison'],row['gene_id'])
            info=gene_info[key]
            info['fc']=row['log2FoldChange']; info['padj']=row['padj']
            if row['protein_id']: info['proteins'].add(row['protein_id'])
            for db in ('swissprot','copepoda'):
                if row.get(db+'_protein_name'): info['names'].add(row[db+'_protein_name'])
            for (tier,cat), dbs in matches.items():
                out={k:row.get(k,'') for k in FIELDS}
                out.update(candidate_tier=tier,candidate_category=cat,matched_database='; '.join(sorted(dbs)))
                writers[tier].writerow(out)
                info['categories'].add(cat); info['tiers'].add(tier)
                s=summary[(row['comparison'],tier,cat)]
                gene=row['gene_id']; s['genes'].add(gene)
                fc=number(row['log2FoldChange']); padj=number(row['padj'])
                if padj is None or fc is None: s['missing_padj'].add(gene)
                elif padj < 0.05 and fc > 0: s['up'].add(gene)
                elif padj < 0.05 and fc < 0: s['down'].add(gene)
                else: s['not_significant'].add(gene)
                counts[tier]+=1
    with SUMMARY.open('w',newline='') as f:
        columns=['comparison','candidate_tier','candidate_category','unique_transcripts','upregulated_padj_lt_0_05','downregulated_padj_lt_0_05','not_significant','missing_statistics']
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader()
        comparisons=['High_P_vs_Control','Moderate_P_vs_Control','High_P_vs_Moderate_P']
        comparisons += sorted({k[0] for k in summary}-set(comparisons))
        for contrast in comparisons:
            for tier,cat,_ in COMPILED:
                s=summary[(contrast,tier,cat)]
                w.writerow(dict(zip(columns,[contrast,tier,cat,len(s['genes']),len(s['up']),len(s['down']),len(s['not_significant']),len(s['missing_padj'])])))
    with GENES.open('w',newline='') as f:
        columns=['comparison','gene_id','protein_count_with_candidate_hit','candidate_tiers','candidate_categories','protein_descriptions','log2FoldChange','padj']
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader()
        for (contrast,gene),info in sorted(gene_info.items()):
            w.writerow({'comparison':contrast,'gene_id':gene,'protein_count_with_candidate_hit':len(info['proteins']),'candidate_tiers':'; '.join(sorted(info['tiers'])),'candidate_categories':'; '.join(sorted(info['categories'])),'protein_descriptions':'; '.join(sorted(info['names'])),'log2FoldChange':info['fc'],'padj':info['padj']})
    print('Screening completed (provisional description-based candidates).')
    print('Direct candidate rows:',f'{counts["Direct"]:,}')
    print('Broader candidate rows:',f'{counts["Broader"]:,}')
    print('Unique comparison/transcript pairs:',f'{len(gene_info):,}')
    for p in (DIRECT,BROAD,SUMMARY,GENES): print('Saved:',p)

if __name__=='__main__': main()
