"""Read-only technical decomposition of existing GSE36761 fibroblast scores. Python 3.9."""
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
PREV = ROOT / 'analysis/major_revision/mcp_counter_check'
FILES = set()
def read(file, **kwargs):
    p = ROOT / file
    FILES.add(p)
    return pd.read_csv(p, sep='\t', **kwargs)
def write(items,name):
    pd.DataFrame(items).to_csv(OUT/name,sep='\t',index=False,float_format='%.12g')
def delta(x):
    return x.loc[case].mean() - x.loc[ctrl].mean()
def record(x,prefix):
    return {prefix+'_TOF':x.loc[case].mean(),prefix+'_donors':x.loc[ctrl].mean(),prefix+'_diff':delta(x)}
def readcheck(file):
    p=PREV/file
    FILES.add(p)
    spec=importlib.util.spec_from_file_location(p.stem,p)
    check=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    return check

for row in read(PREV/'input_sha256.tsv').itertuples():
    p = ROOT / row.file
    FILES.add(p)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256
# Archived checks recalculate existing results only. They read inputs and print validation.
standard=readcheck('verify.py')
custom=readcheck('verify_custom_scores.py')
custom.main()
FILES.update(ROOT/p for p in ['scripts/05_immune_ssgsea.py','scripts/18_gse36761_rv_only_sensitivity.py','data/processed/GSE36761_C1QTNF9_transcript_sum.tsv'])
meta=read('analysis/GSE36761_sample_provenance_corrected.tsv').query('chamber=="RV"').set_index('sample')
assert meta.donor_unit.nunique()==len(meta)==26
case=meta.index[meta.group=='TOF']
ctrl=meta.index[meta.group=='NH']
assert len(case)==22 and sorted(ctrl)==['NH-02','NH-04','NH-06','NH-08']
g=read('data/aux/MCPcounter_genes.txt')
g=g.loc[g['Cell population']=='Fibroblasts','HUGO symbols'].unique().tolist()
m=read(PREV/'marker_coverage.tsv')
assert set(g)==set(m.loc[(m.cell_type=='Fibroblasts')&m.present,'gene']) and len(g)==8
e=read('data/processed/GSE36761_log2_matrix.tsv',index_col=0).loc[:,meta.index]
N=len(e)
assert N==19662 and e.index.is_unique
r=e.rank(method='average').loc[g]
x=e.loc[g]
all_std=read(PREV/'scores_by_donor.tsv',index_col='sample').loc[meta.index]
all_custom=read('results/ssgsea_GSE36761_human.tsv',index_col=0).T.loc[meta.index]
assert (all_std.group==meta.group).all()
# Inspect the actual extrema of the historical running-range score. Integer ranks
# are visited once with the first tied weight. Fractional ranks are never visited.
def diagnose(ser):
    vals=ser.sort_values(kind='stable')
    mass=vals**.25
    seen=vals.loc[(vals==np.floor(vals)) & ~vals.duplicated()]
    step=mass.loc[seen.index].cumsum()/mass.sum()
    gap=seen.diff().fillna(seen.iloc[0])/(N-len(vals))
    path=pd.concat([pd.Series([0.],index=['initial']),step-gap])
    value=path.max()-path.min()
    np.testing.assert_allclose(value,custom.rank_range(ser.to_numpy(),N),atol=2e-12,rtol=0)
    return pd.Series({'range':value,'low':path.idxmin(),'high':path.idxmax(),'min':path.min(),'max':path.max(),
                      'gap_AT_min':gap.get(path.idxmin(),0),'cumweight_AT_min':step.get(path.idxmin(),0)})
omits=[]
for drop in [None]+g:
    members=[v for v in g if v!=drop]
    std=x.loc[members].mean(axis=0)
    custom_diag=r.loc[members].apply(diagnose,axis=0).T
    score=custom_diag['range'].astype(float)
    if drop is None:
        diag=custom_diag.copy()
        np.testing.assert_allclose(std,all_std.Fibroblasts,atol=1e-12,rtol=0)
        np.testing.assert_allclose(score,all_custom.Fibroblasts,atol=2e-12,rtol=0)
    omits.append(dict(omitted=drop or 'none',markers=len(members),**record(std,'MCP'),**record(score,'custom')))
write(omits,'omissions.tsv')
summary=[]
for gene in g:
    rank=r.loc[gene]
    summary.append(dict(gene=gene,**record(x.loc[gene],'expression'),**record(rank*100/N,'rank_percent'),
                        min_TOF=int((diag.low.loc[case]==gene).sum()),min_donors=int((diag.low.loc[ctrl]==gene).sum()),
                        fractional_TOF=int((rank.loc[case]%1!=0).sum()),fractional_donors=int((rank.loc[ctrl]%1!=0).sum())))
write(summary,'markers.tsv')
np.testing.assert_allclose(pd.DataFrame(summary).expression_diff.mean(),omits[0]['MCP_diff'],atol=1e-12)
diag2=[dict(term=k,**record(diag[k].astype(float),'score')) for k in ['max','min','cumweight_AT_min','gap_AT_min','range']]
write(diag2,'rank_components.tsv')
np.testing.assert_allclose(diag2[4]['score_diff'],diag2[0]['score_diff']-diag2[1]['score_diff'],atol=1e-12)
np.testing.assert_allclose(diag2[1]['score_diff'],diag2[2]['score_diff']-diag2[3]['score_diff'],atol=1e-12)
for key,path,p,q,l,h in [
        ('MCP',PREV/'welch_bh.tsv','p_two_sided','bh_10','ci_low','ci_high'),
        ('custom','analysis/GSE36761_RV_only_ssgsea.tsv','PValue','BH_FDR','CI_low','CI_high')]:
    table=read(path)
    assert len(table)==10
    np.testing.assert_allclose(table[q],multipletests(table[p],method='fdr_bh')[1],atol=2e-12,rtol=0)
    scores=all_std if key=='MCP' else all_custom
    claims=[]
    for _,d in table.iterrows():
        a=scores[d.cell_type]
        np.testing.assert_allclose(delta(a),d.mean_diff,atol=2e-12,rtol=0)
        claims.append(dict(claim_id=key+' '+d.cell_type,text='Archived TOF minus donor score difference for '+d.cell_type,p=d[p],q_fdr=d[q],
               ci95=[d[l],d[h]],effect_size=d.mean_diff,effect_kind='score_difference',n=26))
    spec=dict(project='GSE36761 archived '+key,correction='bh',comparisons_run=10,comparisons_reported=10,claims=claims)
    (OUT/(key+'_spec.json')).write_text(json.dumps(spec,indent=2)+'\n')
(OUT/'inputs.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(ROOT))+'\n' for p in sorted(FILES)))
print('PASS two families of 10, 26 independent donors, 8 marker omissions. Python',platform.python_version(),'pandas',pd.__version__,'numpy',np.__version__)
