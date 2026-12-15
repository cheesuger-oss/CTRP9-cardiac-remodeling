from pathlib import Path
from itertools import permutations,product
from anndata.io import read_elem
import h5py
import pandas as pd
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr
out=Path(__file__).resolve().parent
base=Path('analysis/external_validation/GSE345646/results')
with h5py.File(base/'GSE345646_clustered_hvg.h5ad') as h:
    meta=read_elem(h['obs'])
with h5py.File(base/'GSE345646_qc_filtered.h5ad') as h:
    obs=read_elem(h['obs'])
    genes=pd.Index(read_elem(h['var/_index']))
    ref=genes.intersection((out/'reference.txt').read_text().splitlines())
    sets=list(ref)+['C1QTNF9']
    cols=genes.get_indexer(sets)
    assert min(cols)>=0
    x=h['X']
    ptr=x['indptr'][:]
    values=[]
    for i in range(0,len(obs),1000):
        offset=ptr[i:i+1001]
        sl=slice(offset[0],offset[-1])
        block=csr_matrix((x['data'][sl],x['indices'][sl],offset-offset[0]),shape=(len(offset)-1,len(genes)))
        values.append(np.column_stack([block[:,cols].toarray(),block.sum(axis=1).A1]))
counts=pd.DataFrame(np.vstack(values),columns=sets+['total'],index=obs.index)
counts['n']=1
counts['cluster']=meta.loc[obs.index,'leiden_0.5'].astype(str)
counts['fine']=meta.loc[obs.index,'leiden_0.8'].astype(str)
counts['id']=obs.donor.astype(str)
counts['group']=obs.group.astype(str)
def aggregate(frame,keys):
    sums=frame.groupby(keys)[sets+['total','n']].sum()
    log=np.log2(sums[sets].div(sums.total,axis=0)*1e6+.5)
    sums['ecm']=log[ref].mean(axis=1)
    sums['collagen']=log[['COL1A1','COL1A2','COL3A1']].mean(axis=1)
    sums['target']=log.C1QTNF9
    return sums[['n','C1QTNF9','target','ecm','collagen']]
ec=counts[counts.cluster.isin(['5','8','12'])]
fb=counts[counts.cluster=='3']
assert len(ec)==13673 and ec.C1QTNF9.sum()==178 and len(fb)==17786
keys=['group','id']
data=aggregate(ec,keys).join(aggregate(fb,keys),lsuffix='_endo').reset_index()
data.to_csv(out/'4_samples.tsv',sep='\t',index=False)
aggregate(pd.concat([ec,fb]),['cluster','fine','id']).to_csv(out/'4_subgroups.tsv',sep='\t')
def centered(frame,col):
    return (frame[col]-frame.groupby('group')[col].transform('mean')).to_numpy()
a=centered(data,'target_endo')
b=centered(data,'ecm')
r=np.corrcoef(a,b)[0,1]
null=np.array([np.dot(a,np.concatenate(p)) for p in product(*(permutations(b[idx]) for idx in data.groupby('group').indices.values()))])
assert len(null)==3456
print(len(ref),r,len(null),np.mean(abs(null)>=abs(a@b)-1e-10),spearmanr(data.target_endo,data.ecm)[0],np.corrcoef(a,centered(data,'collagen'))[0,1])
rows=[]
for i,row in data.iterrows():
    subset=data.drop(i)
    rows.append([row.id,np.corrcoef(centered(subset,'target_endo'),centered(subset,'ecm'))[0,1]])
print(rows)
pd.DataFrame(rows,columns=['excluded','r']).to_csv(out/'4_omit.tsv',sep='\t',index=False)
