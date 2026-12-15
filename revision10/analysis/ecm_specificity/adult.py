from pathlib import Path
import pandas as pd,statsmodels.api as sm,numpy as np
from statsmodels.stats.multitest import multipletests
D=Path('analysis/ecm_specificity')
x=pd.read_table(D/'adult.tsv',index_col=0)
s=pd.read_table('analysis/new_figure_feasibility/gse345645_deseq2/GSE345645_coldata.tsv',index_col=0).loc[x.index]
z=(x-x.mean())/x.std()
sv=s.filter(regex='^SV')
assert sv.shape==(142,21) and z.notna().all().all()
rows=[]
for label,y in [('all',z),('omit3',z.drop(columns=['COL1A1','COL1A2','COL3A1']))]:
 v=y.mean(axis=1)
 for adj in [True,False]:
  d=sm.add_constant(pd.get_dummies(s.category).astype(float)[['pRV','RVF']])
  if adj:d=d.join(sv)
  assert np.linalg.matrix_rank(d)==d.shape[1]
  f=sm.OLS(v,d).fit(cov_type='HC3',use_t=True)
  for c in ['pRV','RVF','RVF-pRV']:
   t=f.t_test(c); rows.append([label,adj,c,t.effect.item(),*t.conf_int()[0],t.pvalue.item()])
r=pd.DataFrame(rows,columns='set SV contrast diff lo hi p'.split());r['q']=multipletests(r.p,method='fdr_bh')[1]
print(r.round(5));r.to_csv(D/'adult_models.tsv',sep='\t',index=False)
