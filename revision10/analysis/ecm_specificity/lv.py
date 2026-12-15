import pandas as p,numpy as n,statsmodels.api as sm
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
from pathlib import Path
D=Path('analysis/ecm_specificity'); F=D.parent/'ecm_followup'
def save(x,k):
 x.to_csv(D/(k+'.tsv'),sep='\t',index=False)
def bh(x):return multipletests(x,method='fdr_bh')[1]
s=p.read_table(F/'2_samples.tsv',index_col=0)
m=p.read_table('analysis/wgcna_GSE57338_gene_modules.tsv',index_col=0).drop('C1QTNF9')
X=p.read_table('analysis/GSE57338_gene_matrix.tsv',index_col=0).T.loc[s.index,m.index]
M=set(m.index[m.module==3]); U=set(m.index); A=M&set((F/'reference.txt').read_text().split())
assert len(A)==28 and len(M)==788 and len(s)==313 and X.notna().all().all()
P={}
for file in ['c2','naba']:
 for l in (F/(file+'.gmt')).read_text().splitlines():
  k,_,*g=l.split('\t');P[k]=set(g)&U
E=P['REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION']&M
N=P['NABA_MATRISOME']&M
h=p.DataFrame([(k,len(U),len(g),len(g&M),len(g&M)*len(U)/len(M)/len(g),hypergeom.sf(len(g&M)-1,len(U),len(g),len(M))) for k,g in P.items() if 15<=len(g)<=500 or k=='NABA_MATRISOME'],columns='term universe size hits fold p'.split())
h['q']=bh(h.p);save(h.sort_values('p'),'terms');print(h[h.term.isin(['NABA_MATRISOME','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION'])].to_string(index=False),len(h))
def z(x):return (x-x.mean())/x.std()
Z=z(X);y=z(s.target)
C=sm.add_constant(p.get_dummies(s[['group','age','sex']],drop_first=True).astype(float))
Q=n.linalg.qr(C)[0]
def res(a):return a-Q@(Q.T@a)
Y=res(y.values);Y/=n.linalg.norm(Y)
base=sm.OLS(y,C).fit().rsquared
groups=dict(core=A,rest=M-A,all=M,full=E,other=M-E,matrisome=N,remaining=M-N)
scores=p.DataFrame({k:z(Z[sorted(g)].mean(axis=1)) for k,g in groups.items()})
scores['PC']=z(s.M3_eigengene)
save(scores.reset_index(),'scores')
genes=X.agg(['mean','std']).T
for k,g in groups.items(): genes[k]=genes.index.isin(g)
save(genes.reset_index(),'genes')
rows=[]
for pair in [[k] for k in scores]+[['core','rest'],['full','other'],['matrisome','remaining']]:
 d=C.join(scores[pair]); fit=sm.OLS(y,d).fit(cov_type='HC3',use_t=True)
 for k in pair+(['difference'] if len(pair)==2 else []):
  test=fit.t_test(k if k!='difference' else '-'.join(pair))
  delta=fit.rsquared-sm.OLS(y,d.drop(columns=k)).fit().rsquared if k!='difference' else n.nan
  rows.append(('+'.join(pair),k,test.effect.item(),*test.conf_int()[0],delta,test.pvalue.item()))
b=p.DataFrame(rows,columns='model term beta lo hi deltaR2 p'.split());b['q']=bh(b.p);save(b,'models');print(b.iloc[[0,1,8,9,10]].round(5))
rng=n.random.default_rng(914);B=5000
R=res(Z.values).T
def cor(a):return (a@Y)/n.linalg.norm(a,axis=-1)
out=[];balance=[]
for k,g in groups.items():
 for pool,u in [('outside',U-M),('inside',M-g)]:
  if pool=='inside' and len(g)>len(u):continue
  i=genes.index.get_indexer(sorted(g));j=genes.index.get_indexer(sorted(u))
  for bins in range(10,0,-1):
   v=sum(p.qcut(genes[col],bins,labels=False).values*scale for col,scale in [('mean',bins),('std',1)])
   strata=[(j[v[j]==a],sum(v[i]==a)) for a in n.unique(v[i])]
   if all(len(q)>=t for q,t in strata):break
  obs=cor(R[i].sum(0));null=[];stats=[]
  for _ in range(B//50):
   idx=n.column_stack([n.array([rng.choice(q,t,replace=False) for l in range(50)]) for q,t in strata])
   null.extend(cor(R[idx].sum(1)));stats.extend(genes.values[:,:2].astype(float)[idx].mean(1))
  for a,col in enumerate(['mean','std']):
   balance.append((k,pool,col,genes[col].iloc[i].mean(),n.mean(stats,0)[a],genes[col].std()))
  out.append((k,len(g),pool,bins,obs,*n.quantile(null,[.025,.5,.975]),(1+sum(n.abs(null)>=abs(obs)))/(B+1)))
  n.save(D/(k+pool+'.npy'),null)
r=p.DataFrame(out,columns='set size pool bins r low median high p'.split());r['q']=bh(r.p);save(r,'random');print(r.round(4))
save(p.DataFrame(balance,columns='set pool feature observed matched sd'.split()),'balance')
