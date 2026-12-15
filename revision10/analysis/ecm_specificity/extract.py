import pandas as p,numpy as n
x=p.read_excel('data/raw/GSE219101_result_diff2_AAV_CTRP9vsLuc.xlsx')
a=x.filter(regex='^(CTRP9|Luc)_')
assert a.shape==(25990,7) and a.notna().all().all()
print(a.min(),a.max(),(2**a).sum(),(a.iloc[:,:4].mean(axis=1)-a.iloc[:,4:].mean(axis=1)).corr(x.logFC))
g=a.groupby(x.mgi_symbol.str.strip().str.upper()).mean()
g.loc[(g.std(axis=1)>0)&(g.index!='')].to_csv('analysis/ecm_specificity/mouse.tsv',sep='\t')
