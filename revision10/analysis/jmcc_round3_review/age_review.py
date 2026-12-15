"""Exploratory manuscript audit. Uses existing scores. No network reconstruction or original post hoc rerun."""
from pathlib import Path
import pandas as pd, numpy as np, statsmodels, scipy, statsmodels.formula.api as sm
from statsmodels.stats.multitest import multipletests
from scipy.stats import t,f
D=Path(__file__).resolve().parent
A=D.parent
print("pandas numpy statsmodels scipy",pd.__version__,np.__version__,statsmodels.__version__,scipy.__version__)
S=A/'ecm_followup'
raw=pd.read_table(S/'2_samples.tsv',index_col='sample')
assert raw.index.is_unique and len(raw)==313 and raw.age.notna().all()
assert set(raw.index[raw.age<18])==set('GSM1379846 GSM1379858 GSM1379867 GSM1379957'.split())
s=raw.loc[raw.age>=18].copy()
print(s.groupby('group').age.agg(['size','min','max']))
assert len(s)==309
rows=[]
def fit(df,form,interaction=False):
    mod=sm.ols('target~'+form,df).fit(cov_type='HC3',use_t=True)
    assert mod.nobs==len(df)
    # Check model coefficients, HC3 covariance and test probabilities separately by QR.
    X,y=mod.model.exog,mod.model.endog
    Q,R=np.linalg.qr(X)
    B=np.linalg.solve(R,Q.T)
    b=B@y
    h=(Q*Q).sum(axis=1)
    W=B*((y-X@b)/(1-h))
    V=W@W.T
    np.testing.assert_allclose(b,mod.params,atol=1e-10)
    np.testing.assert_allclose(V,mod.cov_params(),atol=1e-10)
    if interaction:
        idx=[i for i,k in enumerate(mod.params.index) if ':' in k]
        assert len(idx)==2
        test=mod.f_test(np.eye(len(b))[idx])
        F=b[idx]@np.linalg.solve(V[np.ix_(idx,idx)],b[idx])/2
        np.testing.assert_allclose(f.sf(F,2,len(y)-len(b)),test.pvalue)
        rows.append(['interaction_F',len(df),float(test.fvalue),None,None,float(test.pvalue)])
    elif form.startswith('score'):
        i=mod.params.index.get_loc('score')
        np.testing.assert_allclose(2*t.sf(abs(b[i])/np.sqrt(V[i,i]),len(y)-len(b)),mod.pvalues.score)
        rows.append(['pooled'+form[5:] if len(df)==309 else df.group.iloc[0],len(df),mod.params.score,*mod.conf_int().loc['score'],mod.pvalues.score])
    return mod
for cov in ['','+age+C(sex)','+age+C(sex)+C(group)','+age+C(sex)+C(group)+fib+endo']:
    fit(s,'score'+cov)
for group,sub in s.groupby('group'):
    fit(sub,'score+age+C(sex)')
interaction=fit(s,'score*C(group)+age+C(sex)',True)
reduced=sm.ols('target~score+age+C(sex)+C(group)',s).fit()
# Ordinary partial R2 describes in-sample fit. It is not an effect transformation of the robust F.
partial_r2=1-interaction.ssr/reduced.ssr
print('incremental partial R2, interaction',partial_r2)
r=pd.DataFrame(rows,columns='model n beta_or_F lower upper p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
assert len(r)==8
ref=pd.read_table(S/'2_models.tsv')
assert ref.model.tolist()==r.model.tolist()
r['effect_size']=np.where(r.model=='interaction_F',partial_r2,r.beta_or_F)
r['effect_kind']=np.where(r.model=='interaction_F','descriptive OLS partial R2','slope')
r.to_csv(D/'age_models.tsv',sep='\t',index=False)
r.merge(ref,on='model',suffixes=('_309','_313')).to_csv(D/'age_comparison.tsv',sep='\t',index=False)
print(r.to_string(index=False))
# Ancillary effect estimates only. No new pairwise significance testing.
m=fit(s,"C(group,Treatment(reference='NF'))+age+C(sex)")
ref=pd.read_table(A/'GSE57338_C1QTNF9_age_sex_adjusted.tsv').set_index('contrast')
rows=[]
for g in ['ICM','DCM']:
    k=next(x for x in m.params.index if x.endswith('[T.'+g+']'))
    rows.append([g+' vs NF',ref.loc[g+' vs NF','adjusted_difference'],m.params[k]])
L=pd.read_table(S/'1_LV.tsv',index_col='sample').loc[s.index]
assert (L.group==s.group).all() and np.allclose(L.target,s.target)
cols=['target','shared','reference']
Z=L[cols]-L.groupby('group')[cols].transform('mean')
prev=pd.read_table(S/'1_compare.tsv').query("adjusted == True").set_index('score')
for g in cols[1:]:
    rows.append(['group-centered Pearson r '+g,prev.loc[g,'LV'],Z.target.corr(Z[g])])
t=pd.DataFrame(rows,columns=['estimate','original_313','age_ge18_309'])
t.to_csv(D/'age_descriptive.tsv',sep='\t',index=False)
print(t.to_string(index=False))
