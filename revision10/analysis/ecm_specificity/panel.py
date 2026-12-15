import pandas as pd,numpy as np
from pathlib import Path
from statsmodels.stats.multitest import multipletests
D=Path('analysis/ecm_specificity')
panel='C1QTNF9 C1QTNF1 C1QTNF2 C1QTNF3 C1QTNF4 C1QTNF5 C1QTNF6 C1QTNF7 C1QTNF8 C1QTNF12 ERFE C1QL1 C1QL2 C1QL3 C1QL4 ADIPOQ ADIPOR1 ADIPOR2 PRKAA1 PRKAA2 PPARGC1A MMP2 MMP9 MMP14 TIMP1 TIMP2 LOX LOXL2 TGFB1 SMAD2 SMAD3 CCN2 COL1A1 COL1A2 COL3A1 FN1 POSTN'.split()
for arm in ['OE','primary_archs4','direct_fit']:
 if arm=='OE':
  x=pd.read_table(D/'OE.tsv')[['gene','logFC','CI.L','CI.R','P.Value','adj.P.Val']]
 else:
  x=pd.read_table(D.parent/'GSE219101_KO_reanalysis'/arm/'genome_wide.tsv')[['gene_symbol','log2FoldChange','ci95_low','ci95_high','pvalue','p_BH_genome']]
 x.columns='gene estimate lo hi raw genome'.split()
 x.gene=x.gene.str.upper().replace({'CTGF':'CCN2','FAM132B':'ERFE','FAM132A':'C1QTNF12'})
 x=x.drop_duplicates('gene',keep=False).set_index('gene').reindex(panel)
 x['p']=x.raw.where(x.index!='C1QTNF9')
 i=x.p.notna();x.loc[i,'q']=multipletests(x.p[i],method='fdr_bh')[1]
 print(arm,i.sum(),x.iloc[0].values[:5],x.index[x.q<.05].tolist(),x.iloc[1:16].q.min())
 x.to_csv(D/(arm+'panel.tsv'),sep='\t')
