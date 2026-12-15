from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests
out=Path(__file__).resolve().parent
def read(name):
    return pd.read_table(out/(name+'.tsv'))
genes=set(read('shared_genes').gene)
lv=pd.read_table('analysis/wgcna_GSE57338_gene_modules.tsv')
rv=pd.read_table('results/wgcna_GSE36761_human_gene_modules.tsv')
assert genes==set(lv.query('module==3').gene)&set(rv.query('module==4').gene)
for k in ['LV','RV']:
    x=read('1_'+k)
    for row in read('1_compare').itertuples():
        a=x[[row.score,'target']]
        if row.adjusted:
            groups=pd.get_dummies(x.group).values.astype(float)
            a=a-groups@np.linalg.lstsq(groups,a,rcond=None)[0]
        assert np.isclose(getattr(row,k),pearsonr(*a.values.T)[0])
for name,raw,adj in [('2_models','p','BH'),('3_pathways','pval','BH18'),('3_omit','pval','padj')]:
    d=read(name)
    np.testing.assert_allclose(multipletests(d[raw],method='fdr_bh')[1],d[adj])
cells=read('4_samples')
assert cells.id.nunique()==11 and cells.C1QTNF9_endo.sum()==178
net=read('5_modules_6_0.25')
assert len(net)==8000 and len(net.query('module==1'))==5841
assert len(set(net.query('module==1').gene)&set(rv.query('module==4').gene))==54
assert read('5_boot').targetIn.sum()==14
print('PASS')
