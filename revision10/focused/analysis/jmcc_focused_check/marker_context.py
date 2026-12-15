"""Descriptive context for the same 8 markers, no tests. Streams existing archived counts."""
from pathlib import Path
import csv,h5py,numpy as np
out=Path(__file__).resolve().parent
base=out.parent/'external_validation/GSE345646'
D=base/'results'
def records(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def category(x):
    return np.array(x['categories']).astype(str)[x['codes'][:]]
gn=[a['gene'] for a in records(out/'fibro/markers.tsv')]
assert len(gn)==8
lookup={r['cluster']:r['cell_type'] for r in records(base/'cluster_annotation_v1.tsv')}
ref={(r['donor'],r['cell_type']):r for r in records(D/'C1QTNF9_pseudobulk_by_donor_celltype.tsv')}
keys=sorted(ref)
ix={k:i for i,k in enumerate(keys)}
sums=np.zeros((len(keys),10),dtype=np.float64)
with h5py.File(D/'GSE345646_clustered_hvg.h5ad') as a,h5py.File(D/'GSE345646_qc_filtered.h5ad') as b:
    assert np.array_equal(a['obs/_index/values'][:],b['obs/_index/values'][:])
    donors=category(b['obs/donor'])
    ct=[lookup[v] for v in category(a['obs/leiden_0.5'])]
    ixrow=np.array([ix[(k,g)] for k,g in zip(donors,ct)])
    assert len(ct)==86722 and len(set(donors))==11
    var=b['var/_index/values'].asstr()[:].tolist()
    assert all(var.count(g)==1 for g in gn+['C1QTNF9'])
    marker=np.zeros(len(var),np.int8)
    for no,g in enumerate(gn+['C1QTNF9'],1):marker[var.index(g)]=no
    x=b['X']; p=x['indptr'][:]
    for start in range(0,len(ct),512):
        sub=p[start:start+513]; cut=slice(sub[0],sub[-1])
        data=x['data'][cut].astype(float)
        hits=marker[x['indices'][cut]]
        counts=np.column_stack([np.add.reduceat(data,sub[:-1]-sub[0])]+[np.add.reduceat(np.where(hits==i,data,0.),sub[:-1]-sub[0]) for i in range(1,10)])
        np.add.at(sums,ixrow[start:start+len(counts)],counts)
assert np.array_equal(sums[:,0],[int(ref[k]['library_size']) for k in keys])
assert np.array_equal(sums[:,-1],[int(ref[k]['C1QTNF9_raw_count']) for k in keys])
with (out/'marker_context.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow(['marker','adult_cell_type','donors_ge20_nuclei','donors_detected','median_CPM'])
    for j,g in enumerate(gn,1):
        result=[]
        for cl in sorted(set(ct)):
            idx=[i for i,k in enumerate(keys) if k[1]==cl and int(ref[k]['nuclei'])>=20]
            if not idx:continue
            c=sums[idx,j]/sums[idx,0]*1e6
            result.append([g,cl,len(idx),int(sum(c>0)),float(np.median(c))])
        w.writerows(result)
print('PASS 8 adult RV marker summaries. Verified all donor-type library and reference counts against archive, n =',len(keys))
