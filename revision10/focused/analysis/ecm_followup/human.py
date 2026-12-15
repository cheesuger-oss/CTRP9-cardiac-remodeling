from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as sm
from scipy.stats import norm, pearsonr
from statsmodels.stats.multitest import multipletests
import sys

out = Path(__file__).resolve().parent
def read(name, **kw):
    return pd.read_csv(name,sep='\t',**kw)
def save(df,name):
    df.to_csv(out/(name+'.tsv'),sep='\t',index=False)
def bh(p):
    return multipletests(p,method='fdr_bh')[1]
def z(x):
    return (x-x.mean())/x.std()
def residual(v,g):
    return v-v.groupby(g).transform('mean')
def corr(a,b):
    a=a-a.mean(axis=-1,keepdims=True)
    b=b-b.mean(axis=-1,keepdims=True)
    return (a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
def sample(x,g,idx,adjust):
    a=x[idx].copy()
    if adjust:
        for group in set(g):
            mask=g==group
            a[:,mask]-=a[:,mask].mean(1,keepdims=True)
    return a

genes=read('analysis/wgcna_ECM_module_overlap_shared_genes.tsv').gene.tolist()
lv=read('analysis/GSE57338_M3_excl_C1QTNF9_eigengene_samples.tsv',index_col='sample')
L=read('analysis/GSE57338_gene_matrix.tsv',index_col=0).T.loc[lv.index]
markers=read('analysis/major_revision/mcp_counter_check/marker_coverage.tsv')
for pop,key in [('Fibroblasts','fib'),('Endothelial cells','endo')]:
    members=L.columns.intersection(markers.loc[markers.cell_type==pop,'gene'])
    lv[key]=z(L[members]).mean(axis=1)
lv['target']=L.C1QTNF9
if sys.argv[1]=='2':
    lv['score']=lv.M3_eigengene
    rows=[]
    def fit(data,formula,label):
        model=sm.ols('target ~ score'+formula,data).fit(cov_type='HC3',use_t=True)
        assert model.nobs==len(data)
        lo,hi=model.conf_int().loc['score']
        rows.append([label,len(data),model.params.score,lo,hi,model.pvalues.score])
    for cov in ['','+age+C(sex)','+age+C(sex)+C(group)','+age+C(sex)+C(group)+fib+endo']:
        fit(lv,cov,'pooled'+cov)
    for group,frame in lv.groupby('group'):
        fit(frame,'+age+C(sex)',group)
    mod=sm.ols('target ~ score*C(group)+age+C(sex)',lv).fit(cov_type='HC3')
    test=mod.f_test(np.eye(len(mod.params))[[i for i,k in enumerate(mod.params.index) if ':' in k]])
    rows.append(['interaction_F',len(lv),float(test.fvalue),None,None,float(test.pvalue)])
    table=pd.DataFrame(rows,columns='model n beta_or_F lower upper p'.split())
    table['BH']=bh(table.p)
    save(table,'2_models')
    save(lv.reset_index(),'2_samples')
    print(table.to_string(index=False))
    sys.exit()
rv=read('analysis/GSE36761_sample_provenance_corrected.tsv').query("chamber=='RV'").set_index('sample')
R=read('data/processed/GSE36761_log2_matrix.tsv',index_col=0).T.loc[rv.index]
assert len(rv)==rv.donor_unit.nunique()==26 and len(lv)==313
assert np.allclose(R.C1QTNF9,np.log2(1+read('data/processed/GSE36761_C1QTNF9_transcript_sum.tsv',index_col=0).T.loc[rv.index].C1QTNF9))
pathways={a[0]:a[2:] for a in (line.strip().split('\t') for line in (out/'c2.gmt').open())}
ref=sorted((set(pathways['REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION']) & set(R) & set(L))-set(genes)-{'C1QTNF9'})
rng=np.random.default_rng(914)
rows=[]
details=[]
for cohort,d,x in [('RV',rv,R),('LV',lv,L)]:
    d['target']=x.C1QTNF9
    d['shared']=z(x[genes]).mean(axis=1)
    d['reference']=z(x[ref]).mean(axis=1)
    assert d[['target','shared','reference']].notna().all().all()
    for gene in genes:
        omitted=z(x[[a for a in genes if a!=gene]]).mean(axis=1)
        for kind,v in [('gene',x[gene]),('omit',omitted)]:
            details.append([cohort,gene,kind,pearsonr(v,d.target)[0],pearsonr(residual(v,d.group),residual(d.target,d.group))[0],*list(v.groupby(d.group).mean().reindex(['NH','TOF','NF','ICM','DCM']))])
    save(d.reset_index(),'1_'+cohort)
save(pd.DataFrame(details,columns='cohort gene kind pooled adjusted NH TOF NF ICM DCM'.split()),'1_gene')
(out/'reference.txt').write_text('\n'.join(ref)+'\n')
for score in ['shared','reference']:
    for adj in [True,False]:
        frames=[]
        rs=[]
        sims=[]
        variance=0
        for cohort,d in [('RV',rv),('LV',lv)]:
            g=d.group.to_numpy()
            idx=np.tile(np.arange(len(g)),(5000,1))
            for group in np.unique(g):
                mask=g==group
                idx[:,mask]=rng.choice(np.where(mask)[0],(len(idx),mask.sum()))
            pair=d[[score,'target']]
            if adj:
                pair=residual(pair,d.group)
            rs.append(pearsonr(*pair.to_numpy().T)[0])
            variance+=1/(len(d)-3-int(adj)*(d.group.nunique()-1))
            sims.append(corr(*[sample(d[k].to_numpy(),g,idx,adj) for k in [score,'target']]))
            frames.append(pd.DataFrame(dict(x=z(pair[score]),y=z(pair.target),rv=int(cohort=='RV'),group=g)))
        frame=pd.concat(frames,ignore_index=True)
        model=sm.ols('y ~ x + x:rv + '+('C(group)' if adj else 'rv'),frame).fit(cov_type='HC3',use_t=True)
        delta=rs[0]-rs[1]
        assert np.isclose(model.params['x:rv'],delta)
        p=2*norm.sf(abs(np.diff(np.arctanh(rs))[0])/np.sqrt(variance))
        ci=np.percentile(sims[0]-sims[1],[2.5,97.5])
        rows.append([score,adj,*rs,delta,*ci,p,model.pvalues['x:rv']])
table=pd.DataFrame(rows,columns='score adjusted RV LV delta lo hi fisher interaction'.split())
for k in ['fisher','interaction']:
    table[k+'_BH']=bh(table[k])
save(table,'1_compare')
print(len(ref),table.to_string(index=False))
