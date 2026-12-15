"""Archive builder. Obtain only 8 marker values and their transcriptome ranks by RV sample."""
from pathlib import Path
import pandas as pd
import sys, io, numpy as np
out=Path(__file__).resolve().parent
root=out if (out/'analysis/jmcc_focused_check').is_dir() else out.parents[2]
def read(path,**kw):
    return pd.read_csv(root/path,sep='\t',**kw)
markers=read('analysis/jmcc_focused_check/fibro/markers.tsv').gene.tolist()
meta=read('analysis/GSE36761_sample_provenance_corrected.tsv').query('chamber=="RV"').set_index('sample')
if '--from-geo' in sys.argv:
    source=read('data/raw/GSE36761_gene_expression_levels_normalized.txt.gz')
    source['symbol']=source['Ensembl Gene ID'].map(read('data/processed/mapping_human_ensg_symbol.tsv',index_col=0).symbol.to_dict())
    full=source.dropna(subset=['symbol']).drop_duplicates('symbol').set_index('symbol').drop(columns='Ensembl Gene ID').sort_index()
    target=read('data/processed/GSE36761_C1QTNF9_transcript_sum.tsv',index_col=0)
    assert len(full)==19661 and 'C1QTNF9' not in full.index and target.index.tolist()==['C1QTNF9']
    assert full.columns.tolist()==target.columns.tolist()
    full=pd.concat([full,target])
    # Match the original project parse and TSV round trip without writing to data/.
    x=pd.read_csv(io.StringIO(np.log2(full+1).to_csv(sep='\t')),sep='\t',index_col=0)[meta.index]
else:
    x=read('data/processed/GSE36761_log2_matrix.tsv',index_col=0)[meta.index]
assert x.shape==(19662,26) and len(set(markers))==8
r=x.rank(method='average').loc[markers].T.add_prefix('rank_')
pd.concat([meta.group,x.loc[markers].T,r],axis=1).to_csv(out/'tof.tsv',index=False,sep='\t')
