from pathlib import Path
import os,re
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,leaves_list
from scipy.spatial.distance import pdist
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
P=Path(__file__).resolve().parent
meta=pd.read_csv(P/'1. eurytemora_metadata.csv')

# Group replicates by treatment without changing sample-to-count alignment
treatment_order = {"Control": 0, "16:1": 1, "32:1": 2}

meta["_order"] = (
    meta["treatment"].astype(str).str.strip().map(treatment_order)
)

if meta["_order"].isna().any():
    raise ValueError(
        "Unexpected treatment labels: "
        + str(meta.loc[meta["_order"].isna(), "treatment"].tolist())
    )

meta = (
    meta.sort_values("_order", kind="stable")
    .drop(columns="_order")
    .reset_index(drop=True)
)

c=pd.read_csv(P/'2. counts_matrix_eurytemora.csv')
d=pd.read_csv(P/'3. Eurytemora_Nutrient_Complete_DGE_Master.csv',low_memory=False)
assert len(meta)==len(c.columns)-1


# Reorder count columns to match treatment and replicate metadata.
# Explicit mapping prevents incorrect sample-to-expression assignments.
column_map = {
    ("Control", "r1"): "Control",
    ("Control", "r2"): "Control.1",
    ("16:1", "r1"): "16:1",
    ("16:1", "r2"): "16:1.1",
    ("32:1", "r1"): "32:1",
    ("32:1", "r2"): "32:1.1",
}

ordered_columns = [
    column_map[(str(t).strip(), str(r).strip().lower())]
    for t, r in zip(meta["treatment"], meta["replicate"])
]

if len(set(ordered_columns)) != len(ordered_columns):
    raise ValueError("Duplicate sample assignments detected.")

missing = [col for col in ordered_columns if col not in c.columns]
if missing:
    raise ValueError(f"Missing count-matrix columns: {missing}")

c = c[["gene_id"] + ordered_columns].copy()

samples=[f'{t}_{str(r).upper()}' for t,r in zip(meta.treatment,meta.replicate)]
c.columns=['transcript_id']+samples
c=c.set_index('transcript_id')
patterns={'Stress response':r'Heat shock and protein folding|Oxidative stress and detoxification',
'Energy metabolism':r'Energy metabolism',
'DNA repair & signaling':r'DNA repair and cellular signaling',
'Growth & molting':r'Growth development and molting',
'Protein turnover':r'Protein degradation|Protein synthesis'}
d['group']=d.transcript_id.astype(str).str.extract(r'_g(\d+)_i\d+',expand=False)
d['padj']=pd.to_numeric(d.padj,errors='coerce')
d['log2FoldChange']=pd.to_numeric(d.log2FoldChange,errors='coerce')
d['significant']=d.padj.lt(.05)
d['score']=np.where(d.significant,-np.log10(d.padj.clip(lower=1e-300)),0)+d.log2FoldChange.abs().clip(upper=15).fillna(0)*.12
d['family']=None
for fam,pat in patterns.items():
 mask=d.family.isna() & d.functional_families.fillna('').str.contains(pat,case=False,regex=True)
 d.loc[mask,'family']=fam
x=d[d.family.notna() & d.group.notna() & d.transcript_id.isin(c.index)].copy()
x=x.sort_values(['significant','score'],ascending=False).drop_duplicates('group')
s=pd.concat([x[x.family.eq(fam)].head(6) for fam in patterns],ignore_index=True)
if len(s)!=30:raise ValueError(f'Only {len(s)} groups selected')
print('Selected:',s.family.value_counts().to_dict(),'; significant:',int(s.significant.sum()))
M=np.log2(c.loc[s.transcript_id,samples].to_numpy(float)+1)
Z=np.divide(M-M.mean(1,keepdims=True),M.std(1,keepdims=True),out=np.zeros_like(M),where=M.std(1,keepdims=True)>1e-9)
order=leaves_list(linkage(pdist(Z),method='average'))
s=s.iloc[order].reset_index(drop=True);Z=Z[order]
labels=[]
for _,r in s.iterrows():
 name=r.candidate_gene_symbol if pd.notna(r.candidate_gene_symbol) else r.representative_protein_name
 name=str(name)[:34] if pd.notna(name) else 'g'+str(r.group)
 labels.append(f'{name} (g{r.group})')
plt.rcParams.update({'font.family':'Arial','font.weight':'bold'})
fig=plt.figure(figsize=(11,10.4),facecolor='white')
ax=fig.add_axes([.055,.15,.40,.74])
im=ax.imshow(Z,aspect='auto',cmap=LinearSegmentedColormap.from_list('expression',['#2463A6','#F7F7F7','#B82D35']),vmin=-2,vmax=2,interpolation='nearest')
ax.set_xticks(range(len(samples)),samples,rotation=55,ha='right',fontsize=12,fontweight='bold')
ax.set_yticks(range(len(labels)),labels,fontsize=11,fontweight='bold')
ax.yaxis.tick_right();ax.tick_params(axis='both',length=0);ax.tick_params(axis='y',pad=5)
fig.canvas.draw();ren=fig.canvas.get_renderer()
bar_left=max(t.get_window_extent(ren).x1 for t in ax.get_yticklabels())/fig.get_window_extent(ren).width+.035
if bar_left+.09>=1:raise RuntimeError('Gene labels too long for canvas; increase figsize width')
cax=fig.add_axes([bar_left,.35,.020,.34]);cb=fig.colorbar(im,cax=cax)
cb.set_ticks([-2,-1,0,1,2]);cb.ax.tick_params(labelsize=12)
for t in cb.ax.get_yticklabels():t.set_fontweight('bold')
cb.ax.set_title('Row Z-score',fontsize=12,fontweight='bold',pad=10)
fig.text((.055+bar_left+.065)/2,.967,'Selected gene-associated expression profiles',ha='center',va='center',fontsize=18,fontweight='bold')
fig.text(.055,.025,'One representative transcript per de novo assembly gene group; putative gene identities.',fontsize=9.5,color='#555555')
out=P/'Eurytemora_nutrient_selected_genes_heatmap.png'
dpi=int(os.environ.get('HEATMAP_DPI','1200'))
fig.savefig(out,dpi=dpi,bbox_inches='tight',pad_inches=.12)
plt.close(fig)
print('Saved:',out,'dpi:',dpi)
