from pathlib import Path
import pandas as pd
D=Path(__file__).parent;F=D.parent/'ecm_followup'
x=pd.read_table(F/'shared_genes.tsv').iloc[:,:4]
p={}
for f in ['c2','naba']:
 for s in (F/(f+'.gmt')).read_text().splitlines():
  k,url,*g=s.split('\t');p[k]=set(g)
for col,k in [('Reactome','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION'),('NABA','NABA_MATRISOME')]:
 x[col]=x.gene.isin(p[k]).astype(int)
x['C2_terms']=[';'.join(k for k,g in p.items() if gene in g and k!='NABA_MATRISOME') or 'none' for gene in x.gene]
x['higher_all']=(x[['TOF','ICM','DCM']]>0).all(axis=1)
assert len(x)==11 and x.higher_all.sum()==10
print(x[['gene','Reactome','NABA','higher_all']])
x.to_csv(D/'membership.tsv',sep='\t',index=False)
