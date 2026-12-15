from pathlib import Path
import pandas as pd
import numpy as np
from anndata.io import read_elem
import h5py
from scipy.sparse import csr_matrix
out=Path(__file__).resolve().parent
def read(p):
    return pd.read_csv(p,sep='\t')
def ortholog(species):
    d=read('analysis/new_figure_feasibility/signature_fgsea/ensembl116_mouse_'+species+'_one2one.tsv')
    return d[~d.mouse_key.duplicated(False)&~d.other_key.duplicated(False)].set_index('mouse_key').other_key
data=read(out/'1_gene.tsv').query("kind=='gene'")
rv=data.query("cohort=='RV'").set_index('gene')
lv=data.query("cohort=='LV'").set_index('gene')
table=pd.DataFrame(dict(TOF=rv.TOF-rv.NH,ICM=lv.ICM-lv.NF,DCM=lv.DCM-lv.NF,RV_partial=rv.adjusted,LV_partial=lv.adjusted))
table['mouse']=ortholog('human').reset_index().set_index('other_key').mouse_key
table['rat']=table.mouse.map(ortholog('rat'))
def effect(path,key,name):
    d=read(path)
    d.index=d[key].str.upper()
    return d.loc[~d.index.duplicated(False),name]
for cohort,acc in [('PAB','210180'),('MCT','119754')]:
    table[cohort]=table.rat.map(effect('results/limma_GSE'+acc+'_rat.tsv','gene','logFC'))
table['gain']=table.mouse.map(effect('data/processed/GSE219101_AAV_CTRP9.tsv','mgi_symbol','logFC'))
for fit in ['primary_archs4','direct_fit']:
    table[fit]=table.mouse.map(effect('analysis/GSE219101_KO_reanalysis/'+fit+'/genome_wide.tsv','gene_symbol','log2FoldChange'))
base=Path('analysis/external_validation/GSE345646')
with h5py.File(base/'results/GSE345646_clustered_hvg.h5ad') as h:
    cluster=read_elem(h['obs'])['leiden_0.5'].astype(int)
with h5py.File(base/'results/GSE345646_qc_filtered.h5ad') as h:
    obs=read_elem(h['obs'])
    genes=pd.Index(read_elem(h['var/_index']))
    names=genes.intersection(table.index)
    cols=genes.get_indexer(names)
    x=h['X']
    ptr=x['indptr'][:]
    chunks=[]
    for i in range(0,len(obs),1024):
        off=ptr[i:i+1025]
        region=slice(off[0],off[-1])
        block=csr_matrix((x['data'][region],x['indices'][region],off-off[0]),shape=(len(off)-1,len(genes)))
        chunks.append(np.column_stack([block[:,cols].toarray(),block.sum(axis=1).A1]))
counts=pd.DataFrame(np.vstack(chunks),columns=list(names)+['library'],index=obs.index)
counts['type']=cluster.map(read(base/'cluster_annotation_v1.tsv').set_index('cluster').cell_type)
counts['id']=obs.donor
sums=counts.groupby(['type','id'],observed=True).sum()
sums.to_csv(out/'shared_counts.tsv',sep='\t')
med=sums[names].div(sums.library,axis=0).mul(1e6).groupby(level=0).median()
table['top_median_CPM_type']=med.idxmax().where(med.max()>0)
table['median_CPM']=med.max()
table.to_csv(out/'shared_genes.tsv',sep='\t',na_rep='NA')
print(table.round(2).to_string())
