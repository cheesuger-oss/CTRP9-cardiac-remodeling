"""Patient influence diagnostics and a Huber sensitivity estimate. Run after inputs.R."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import scipy
import statsmodels
from statsmodels.regression.linear_model import OLS
from statsmodels.robust.robust_linear_model import RLM
from statsmodels.robust.norms import HuberT

D = Path(__file__).resolve().parent
def read(f): return pd.read_csv(D/f, sep='\t')
def out(df, name): df.to_csv(D/name, sep='\t', float_format='%.14g', index=False, na_rep='NA')
def check(x,y): np.testing.assert_allclose(x,y,rtol=0,atol=1e-9)
print(sys.version, np.__version__,pd.__version__,scipy.__version__,statsmodels.__version__)
p=read('.patients.tsv')
q=read('plot.tsv')
assert len(q)==133 and len(p)==105 and q.group.value_counts().to_dict()=={'NF':28,'pRV':73,'RVF':32}
assert q.query('group=="NF"')[['score_resid','target_resid']].isna().all().all()
assert q.query('group!="NF"').group.tolist()==p.group.tolist()
check(q.query('group!="NF"')[['score','target_log2']],p[['score','target_log2']])
A=np.column_stack((np.ones(len(p)),p.group.eq('RVF'),p[['SV'+str(i) for i in range(1,22)]],p.score))
y=p.target_log2.to_numpy()
assert np.isfinite(A).all() and np.isfinite(y).all() and A.shape==(105,24)
def fit(x,t):
    assert np.linalg.matrix_rank(x)==24
    nuisance=x[:,:-1]
    z=np.column_stack((x[:,-1],t))
    e=z-nuisance@np.linalg.lstsq(nuisance,z,rcond=None)[0]
    f=OLS(t,x).fit(cov_type='HC3',use_t=True)
    check(f.params[-1], e[:,0]@e[:,1]/(e[:,0]@e[:,0]))
    return np.corrcoef(e.T)[1,0], f, e
r,f,e=fit(A,y)
check(q.query('group!="NF"')[['score_resid','target_resid']],e)
old=read('../../jmcc_focused_check/primary.tsv').iloc[0]
check([r,f.df_resid,f.params[-1],f.bse[-1],*f.conf_int()[-1]],
      [old.partial_r,old.df,old.estimate,old.HC3_SE,old.lo,old.hi])
rows=[]
for i in range(len(p)):
    k=np.arange(len(p))!=i
    ri,fi,_=fit(A[k],y[k])
    rows.append(dict(omitted=i+1,group=p.group.iloc[i],zero=int(y[i]==0),
                     n=int(fi.nobs),partial_r=ri,slope=fi.params[-1],
                     delta_r=ri-r,delta_slope=fi.params[-1]-f.params[-1]))
loo=pd.DataFrame(rows)
qr=read('qr_check.tsv')
check(loo[qr.columns],qr)
out(loo,'loo.tsv')
print('OLS',r,f.params[-1],f.bse[-1],f.conf_int()[-1])
print(loo.groupby('zero')[['partial_r','slope']].agg(['min','max','size']))
print(loo.loc[[loo.partial_r.idxmin(),loo.partial_r.idxmax(),loo.slope.idxmin(),loo.slope.idxmax()]].to_string(index=False))
print('sign reversals',sum(np.sign(loo.partial_r)!=np.sign(r)),sum(np.sign(loo.slope)!=np.sign(f.params[-1])))
m=RLM(y,A,M=HuberT(t=1.345)).fit(scale_est='mad',cov='H1',conv='coefs',maxiter=1000,tol=1e-10)
hist=m.fit_history
delta=np.abs(hist['params'][-1]-hist['params'][-2]).max()
assert hist['iteration']<1000 and delta<1e-10 and m.scale>0 and not m.use_t
hc=read('huber_check.tsv').iloc[0]
check([m.params[-1],m.bse[-1],m.scale],[hc.slope,hc.H1_se,hc.mad0])
print('Huber',m.params[-1],m.bse[-1],m.conf_int()[-1],m.scale,hist['iteration'],delta)
print('Huber weights <1',sum(m.weights<1),'of which zero',sum((m.weights<1)&(y==0)))
print('range of zero weights',min(m.weights[y==0]),max(m.weights[y==0]))
print('R QR max differences',abs(loo[qr.columns]-qr).max().to_dict())
print('R Huber maximum difference',max(abs(m.params[-1]-hc.slope),abs(m.bse[-1]-hc.H1_se)))
summary=pd.DataFrame([dict(method=name,n=int(a.nobs),slope=a.params[-1],se=a.bse[-1],
                           lo95=a.conf_int()[-1,0],hi95=a.conf_int()[-1,1]) for name,a in
                           [('OLS_HC3_t81',f),('Huber_MAD_H1_normal',m)]])
out(summary,'summary.tsv')
# Remove only the known, successful run's own temporary patient matrix.
if (D/'.patients.tsv').is_file() and not (D/'.patients.tsv').is_symlink():
    (D/'.patients.tsv').unlink()
