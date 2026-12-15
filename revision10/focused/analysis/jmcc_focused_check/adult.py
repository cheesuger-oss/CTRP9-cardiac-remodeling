"""Post hoc adult RV check. Decisions fixed in ../jmcc_literature_transfer/QA.md.
From the project root run .venv/bin/python -B analysis/jmcc_focused_check/adult.py.
"""
from pathlib import Path
import csv,gzip,io,subprocess,json,platform,sys
import numpy as np
import pandas as pd
import scipy,statsmodels
from statsmodels.api import OLS
from statsmodels.stats.multitest import multipletests

D=Path(__file__).resolve().parent
A=D.parent
R=A.parent
J=A/'jmcc_literature_transfer'
N=A/'new_figure_feasibility'
target='C1QTNF9'
def read(p): return pd.read_csv(p,sep='\t')
def save(x,p): x.to_csv(D/p,sep='\t',index=False,float_format='%.13g',na_rep='NA')
g=read(J/'gene_check.tsv').query('role=="shared"').gene.tolist()
assert len(g)==len(set(g))==11 and target not in g and 'GLYATL2' in g
assert set(g)==set(read(A/'wgcna_ECM_module_overlap_shared_genes.tsv').gene)
meta=read(N/'gse345645_deseq2/GSE345645_coldata.tsv').set_index('sample_name',verify_integrity=True)
lvid=read(R/'data/processed/GSE57338_titles.tsv')['sample'].str.split().str[0]
keep=~meta.index.isin(lvid)
assert len(meta)==142 and len(set(lvid))==313 and sum(keep)==133
assert meta[keep].category.value_counts().to_dict()=={'NF':28,'RVF':32,'pRV':73}
with gzip.open(N/'GSE345645_series_matrix.txt.gz','rt') as f:
    rows=[r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ('!Sample_title','!Sample_characteristics_ch1')]
titles,tissue,status,rin,pool,run=rows
assert all('library prep_pool:' in t for t in pool) and all('sequencing run:' in t for t in run)
assert set(titles)==set(meta.title)
for label,vec in [('pool',pool),('run',run)]:
    assert len(set(vec))==2
    meta[label]=meta.title.map(dict(zip(titles,vec))).eq(sorted(set(vec))[1]).astype(float)
cmd=[str(R/'.toolchain/miniconda3/envs/r_deseq_fig/bin/Rscript'),str(D/'read_counts.R')]
raw=read(io.BytesIO(subprocess.check_output(cmd,cwd=R))).set_index('sample_name',verify_integrity=True)
assert set(raw.index)==set(meta.index)
log=np.log2(1+raw.loc[meta.index,g+[target]])
assert np.isfinite(log.values).all()
z=(log[g]-log.loc[keep,g].mean())/log.loc[keep,g].std(ddof=1)
assert np.allclose(z[keep].mean(),0) and np.allclose(z[keep].std(),1)
score=z.mean(axis=1).values
group=meta.category.values
case=(group!='NF')
y=log[target].values
def design(mask,model):
    cols=['SV'+str(i) for i in range(1,int(model)+1)] if model!='technical' else ['pool','run']
    levels=[lv for lv in ['NF','pRV','RVF'] if lv in group[mask]]
    x=np.column_stack([(group==lv).astype(float) for lv in levels]+[meta[s].to_numpy() for s in cols])[mask]
    assert np.linalg.matrix_rank(x)==x.shape[1]
    return x
def residual_r(x,a,b):
    v=np.column_stack([a,b])
    co,_,rank,_=np.linalg.lstsq(x,v,rcond=None)
    if rank<x.shape[1]:return np.nan
    e=v-x@co
    return (e[:,0]@e[:,1])/np.sqrt((e[:,0]@e[:,0])*(e[:,1]@e[:,1]))
def fit(y,x):
    assert np.linalg.matrix_rank(x)==x.shape[1]
    h=np.sum(x*np.linalg.pinv(x).T,axis=1)
    assert h.max()<1-1e-7
    return OLS(y,x).fit(cov_type='HC3',use_t=True)
def contrast(fit,weights):
    t=fit.t_test(weights)
    l,u=t.conf_int()[0]
    return dict(n=int(fit.nobs),df=int(fit.df_resid),estimate=t.effect.item(),HC3_SE=t.sd.item(),lo=l,hi=u,p=t.pvalue.item())
def analyze(mask,sv,s):
    c=mask&case
    x=design(c,sv)
    r=residual_r(x,s[c],y[c])
    assoc=fit(y[c],np.column_stack([x,s[c]]))
    a=contrast(assoc,np.eye(len(assoc.params))[-1])
    assert np.sign(a['estimate'])==np.sign(r)
    tf=fit(s[mask],design(mask,sv))
    w=np.zeros(len(tf.params))
    w[:3]=[0,-1,1]
    b=contrast(tf,w.copy())
    w[:3]=[-1,1,0]
    h=contrast(tf,w)
    return [dict(endpoint='target_slope_per_score',partial_r=r,**a),dict(endpoint='RVF_minus_pRV',**b),dict(endpoint='pRV_minus_NF',**h)]
def boot():
    rng=np.random.default_rng(20261214)
    c=keep&case
    x,s,t=design(c,21),score[c],y[c]
    strata=[np.flatnonzero(group[c]==k) for k in ['pRV','RVF']]
    vals=[]
    dropped=0
    while len(vals)<10000:
        idx=np.concatenate([rng.choice(i,len(i),replace=True) for i in strata])
        r=residual_r(x[idx],s[idx],t[idx])
        if np.isfinite(r): vals.append(r)
        else: dropped+=1
        assert dropped<1000
    return (*np.percentile(vals,[2.5,97.5]), dropped)
primary=pd.DataFrame(analyze(keep,21,score))
primary['p_Holm3']=multipletests(primary.p,method='holm')[1]
lo,hi,dropped=boot()
primary.loc[0,['r_lo','r_hi']]=[lo,hi]
save(primary,'primary.tsv')
print(primary.to_string(index=False))
sens=[]
for pop,mask in [('exclude9',keep),('all',np.ones(142,dtype=bool))]:
    for sv in [21,10,0,'technical']:
        for row in analyze(mask,sv,score):
            row.pop('p')
            sens.append(dict(population=pop,adjustment=sv,**row))
save(pd.DataFrame(sens),'sensitivity.tsv')
loo=[]
for gene in g:
    a,b,c=analyze(keep,21,z.drop(columns=gene).mean(axis=1).to_numpy())
    loo.append(dict(omitted=gene,partial_r=a['partial_r'],slope=a['estimate'],RVF_minus_pRV=b['estimate'],pRV_minus_NF=c['estimate']))
save(pd.DataFrame(loo),'leave_one_gene.tsv')
pairs=pd.DataFrame(dict(group=group[keep&case],score=score[keep&case],target_log2=y[keep&case]))
save(pairs.sort_values(['group','score']),'patient_scatter.tsv')
groups=[]
for level,d in pairs.groupby('group'):
    groups.append(dict(group=level,n=len(d),raw_r=d.score.corr(d.target_log2)))
save(pd.DataFrame(groups),'raw_direction.tsv')
(D/'runtime.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,statsmodels=statsmodels.__version__,seed=20261214,bootstrap_valid=10000,bootstrap_failed=dropped),indent=2)+'\n')
