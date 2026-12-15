from pathlib import Path
import numpy as np,pandas as pd,statsmodels.formula.api as sm
from statsmodels.stats.multitest import multipletests
D=Path(__file__).parent; A=D.parent
t=pd.read_table(A/'wgcna_GSE57338_gene_modules.tsv')
g=t.loc[(t.module==3)&(t.gene!='C1QTNF9'),'gene']
X=pd.read_table(A/'GSE57338_gene_matrix.tsv',index_col=0).T
assert len(g)==g.nunique()==788 and len(X)==313
z=X[g]; z=(z-z.mean())/z.std()
v,U=np.linalg.eigh(z.to_numpy()@z.to_numpy().T)
pc=pd.Series(U[:,-1],index=X.index)
pc*=np.sign(pc.corr(z.mean(axis=1)))/pc.std()
print('variance fraction, r_mean',v[-1]/v.sum(),pc.corr(z.mean(axis=1)))
s=pd.read_table(A/'ecm_followup/2_samples.tsv',index_col='sample')
s['score']=pc
assert np.allclose(s.target,X.loc[s.index,'C1QTNF9'])
print('archived, target',s.score.corr(s.M3_eigengene),s.score.corr(s.target))
s[['group','score']].to_csv(D/'independent_PC.tsv',sep='\t')
rows=[]
for k in ['','+age+C(sex)','+age+C(sex)+C(group)','+age+C(sex)+C(group)+fib+endo','DCM','ICM','NF']:
 sub=s if k not in ['DCM','ICM','NF'] else s[s.group==k]
 f=sm.ols('target~score'+(k if len(sub)==313 else '+age+C(sex)'),sub).fit(cov_type='HC3',use_t=True)
 rows.append([k or 'all',len(sub),f.params.score,*f.conf_int().loc['score'],f.pvalues.score])
f=sm.ols('target~score*C(group)+age+C(sex)',s).fit(cov_type='HC3')
q=f.f_test(np.eye(len(f.params))[[i for i,k in enumerate(f.params.index) if ':' in k]])
rows.append(['interaction',len(s),float(q.fvalue),np.nan,np.nan,float(q.pvalue)])
r=pd.DataFrame(rows,columns='model n beta_or_F lo hi p'.split());r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(D/'orientation.tsv',sep='\t',index=False)
print(r.iloc[2:].round(6).to_string(index=False))
