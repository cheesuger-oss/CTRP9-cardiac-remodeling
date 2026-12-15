"""Validate the compact derived inputs without the original DESeq2 object or transcriptome."""
import os, sys, tempfile, subprocess, shutil
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.stats.multitest import multipletests
base=Path(__file__).resolve().parent
d=Path('analysis/jmcc_focused_check')
fig=Path('analysis/jmcc_fig5_final')
def table(f):
    return pd.read_csv(base/f,sep='\t')
def close(x,y):
    np.testing.assert_allclose(x,y,atol=1e-8,rtol=1e-8,equal_nan=True)
def equal_frames(a,b):
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-8,atol=1e-8)
def projected(x,y):
    b,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
    assert rank==x.shape[1]
    e=y-x@b
    return (e[:,0]@e[:,1])/np.sqrt((e[:,0]@e[:,0])*(e[:,1]@e[:,1]))
a=table('adult.tsv')
genes=table('analysis/wgcna_ECM_module_overlap_shared_genes.tsv').gene.tolist()
assert len(a)==142 and len(genes)==len(set(genes))==11 and 'C1QTNF9' not in genes
keep=a.matched.eq(0).to_numpy()
case=a.group.ne('NF').to_numpy()
assert keep.sum()==133 and (case&keep).sum()==105
lx=np.log2(1+a[genes])
z=(lx-lx[keep].mean())/lx[keep].std()
score=z.mean(axis=1).to_numpy()
target=np.log2(1+a.C1QTNF9.to_numpy())
def cov(sv):
    return ['pool','run'] if sv=='technical' else ['SV'+str(i+1) for i in range(int(sv))]
def model(k,sv,sc):
    x=np.column_stack((np.ones(len(a)),a.group.eq('RVF'),a[cov(sv)]))
    m=case&k
    res=projected(x[m],np.column_stack((sc[m],target[m])))
    fit=OLS(target[m],np.column_stack((x[m],sc[m]))).fit(cov_type='HC3',use_t=True)
    c=np.column_stack((x,a.group.eq('NF')))[k]
    h=OLS(sc[k],c).fit(cov_type='HC3',use_t=True)
    vals=[]
    for f,col,sign in [(fit,-1,1),(h,1,1),(h,-1,-1)]:
        vals.append([f.nobs,f.df_resid,sign*f.params[col],f.bse[col],*np.sort(sign*f.conf_int()[col])])
    return np.array(vals),res,fit,h
ss=table(d/'sensitivity.tsv')
assert len(ss)==24
for (pop,sv),g in ss.groupby(['population','adjustment']):
    est,r,_,_=model(keep if pop=='exclude9' else np.ones(len(a),bool),sv,score)
    close(g.iloc[:,4:].values,est)
    close(g.partial_r.iloc[0],r)
for row in table(d/'leave_one_gene.tsv').itertuples():
    est,r,_,_=model(keep,21,z.drop(columns=row.omitted).mean(axis=1).to_numpy())
    close([r,*est[:,2]],list(row)[2:])
est,r,f,h=model(keep,21,score)
p=table(d/'primary.tsv')
close(est,p[['n','df','estimate','HC3_SE','lo','hi']])
pv=np.array([f.pvalues[-1],h.pvalues[1],h.pvalues[-1]])
close(pv,p.p)
close(multipletests(pv,method='holm')[1],p.p_Holm3)
close(r,p.partial_r.iloc[0])
m=case&keep
x=np.column_stack((np.ones(len(a)),a.group.eq('RVF'),a[cov(21)]))[m]
pair=np.column_stack((score[m],target[m]))
rng=np.random.default_rng(20261214)
strata=[np.flatnonzero(a.group[m].to_numpy()==lv) for lv in ['pRV','RVF']]
boot=[]
for i in range(10000):
    j=np.concatenate([rng.choice(s,len(s),replace=True) for s in strata])
    boot.append(projected(x[j],pair[j]))
close(np.percentile(boot,[2.5,97.5]),[p.r_lo.iloc[0],p.r_hi.iloc[0]])
print('PASS adult primary, Holm, all adjustment sets, gene omissions and 10,000 stratified resamples')
plot=table(fig/'stats/plot.tsv')
a['score']=score
a['target_log2']=target
u=a[keep].copy()
u['group']=pd.Categorical(u.group,categories=['NF','pRV','RVF'],ordered=True)
u=u.sort_values(['group','score','target_log2'])
assert u.group.tolist()==plot.group.tolist()
close(u[['score','target_log2']],plot[['score','target_log2']])
with tempfile.TemporaryDirectory(dir=base) as tmp:
    tmp=Path(tmp)
    for folder in [d,fig/'stats',fig/'forest',Path('analysis/ecm_followup')]:
        shutil.copytree(base/folder,tmp/folder)
    shutil.copy(base/'analysis/wgcna_ECM_module_overlap_shared_genes.tsv',tmp/'analysis')
    w=u[u.group!='NF'][['group','score','target_log2',*cov(21)]]
    w.to_csv(tmp/fig/'stats/.patients.tsv',sep='\t',index=False)
    for area,script,files in [('stats','robust.py',['loo.tsv','summary.tsv']),('forest','intervals.py',['plot.tsv'])]:
        for name in files:
            (tmp/fig/area/name).unlink()
        subprocess.run([sys.executable,'-B',str(tmp/fig/area/script)],cwd=tmp,check=True,stdout=subprocess.PIPE)
        for name in files:
            equal_frames(table(fig/area/name),pd.read_csv(tmp/fig/area/name,sep='\t'))
print('PASS plots, 105 patient omissions, Huber regression, and all marginal correlation intervals')

v=table('tof.tsv')
case=v.group.eq('TOF').to_numpy()
assert len(v)==26 and case.sum()==22
fib=d/'fibro'
members=table(fib/'markers.tsv').gene.tolist()
def contrast(u):
    u=np.array(u)
    b=u[case].mean()
    c=u[~case].mean()
    return [b,c,b-c]
def walk(values):
    order=np.argsort(values,kind='stable')
    h=values[order]
    sel=(h==np.floor(h))&np.r_[True,np.diff(h)>0]
    cum=np.cumsum(h[sel]**.25)/sum(h**.25)
    gap=np.diff(np.r_[0,h[sel]])/(19662-len(h))
    path=np.r_[0,cum-gap]
    k=path.argmin()
    return [max(path),min(path),np.r_[0,cum][k],np.r_[0,gap][k],np.ptp(path),order[sel][k-1] if k else -1]
for row in table(fib/'omissions.tsv').itertuples():
    g=[gene for gene in members if gene!=row.omitted]
    raw=v[g].to_numpy()
    ranks=v[['rank_'+s for s in g]].to_numpy()
    info=np.array([walk(a) for a in ranks])
    close([len(g),*contrast(raw.mean(axis=1)),*contrast(info[:,4])],list(row)[2:])
    if row.omitted=='none':
        close([contrast(info[:,i]) for i in range(5)],table(fib/'rank_components.tsv').iloc[:,1:])
        for j,record in enumerate(table(fib/'markers.tsv').itertuples()):
            frac=ranks[:,j]%1!=0
            low=info[:,5]==j
            close([*contrast(raw[:,j]),*contrast(ranks[:,j]*100/19662),low[case].sum(),low[~case].sum(),
                   frac[case].sum(),frac[~case].sum()],list(record)[2:])
print('PASS TOF 8 markers, rank decomposition and deletions from 26 public RV profiles')
