from pathlib import Path
import pandas as pd,numpy as np
from collections import Counter
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
D=Path('analysis/ecm_specificity');F=D.parent/'ecm_followup'
a=pd.read_table(F/'3_pathways.tsv')
a=a[(a.arm=='gain')&a.pathway.isin(['REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION','REACTOME_COLLAGEN_FORMATION','KEGG_ECM_RECEPTOR_INTERACTION'])]
assert len(a)==3 and all(a.NES<0)
c=Counter(g for row in a.leadingEdge for g in set(row.split(',')))
sig=sorted(k for k,v in c.items() if v>=2)
assert 'C1QTNF9' not in sig
pd.Series([c[k] for k in sig],index=sig,name='count').to_csv(D/'fixed.tsv',sep='\t')
print(sig)
rows=[];cov=pd.DataFrame(index=sig)
for cohort,meta,path,ref in [('TOF','1_RV','data/processed/GSE36761_log2_matrix.tsv','NH'),('LV','2_samples','analysis/GSE57338_gene_matrix.tsv','NF')]:
 s=pd.read_table(F/(meta+'.tsv'),index_col=0)
 x=pd.read_table(path,index_col=0).T.loc[s.index].reindex(columns=sig)
 x=x.loc[:,x.notna().all()&(x.std()>0)]
 cov[cohort]=cov.index.isin(x.columns)
 z=(x-x.mean())/x.std()
 for label,y in [('all',z),('omit3',z.drop(columns=['COL1A1','COL1A2','COL3A1'],errors='ignore'))]:
  v=y.mean(axis=1);s[label]=v
  u=v[s.group!=ref];w=v[s.group==ref]
  t=ttest_ind(u,w,equal_var=False)
  rows.append([cohort,label,y.shape[1],len(u),len(w),u.mean()-w.mean(),*t.confidence_interval(),t.pvalue])
 s[['group','all','omit3']].to_csv(D/(cohort+'scores.tsv'),sep='\t')
r=pd.DataFrame(rows,columns='cohort set genes cases controls diff lo hi p'.split());r['q']=multipletests(r.p,method='fdr_bh')[1]
print(r);r.to_csv(D/'transfer.tsv',sep='\t',index=False);cov.to_csv(D/'coverage.tsv',sep='\t')
