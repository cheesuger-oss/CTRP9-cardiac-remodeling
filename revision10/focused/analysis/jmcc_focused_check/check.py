"""Reconcile Python fits against independently evaluated R contrasts and construct the Light review input."""
from pathlib import Path
import json, math, csv
D=Path(__file__).resolve().parent
def rows(p):
    with (D/p).open() as h: return list(csv.DictReader(h,delimiter='\t'))
main=rows('primary.tsv')
other=rows('crosscheck/hc3.tsv')
print('R columns:',list(other[0]))
print('R values:',list(other[0].values()))
assert len(main)==len(other)==3
# Light uses q_fdr as its single adjusted-value input even for Holm. This is not an FDR.
spec={'project':'GSE345645 adult shared score, post hoc','correction':'holm','comparisons_run':3,'comparisons_reported':3,'claims':[]}
for i,m in enumerate(main):
    assert int(m['n'])==[105,133,133][i]
    est=float(m['estimate']);lo=float(m['lo']);hi=float(m['hi'])
    assert lo<est<hi
    assert float(m['p_Holm3'])>=float(m['p'])
    spec['claims'].append(dict(claim_id=m['endpoint'],text='Exploratory estimate, HC3',effect_size=est,
        effect_kind=['log2 expression per score unit','adjusted score difference','adjusted score difference'][i],
        n=int(m['n']),p=float(m['p']),q_fdr=float(m['p_Holm3']),ci95=[lo,hi]))
assert len(rows('sensitivity.tsv'))==24 and len(rows('leave_one_gene.tsv'))==11
assert len(rows('patient_scatter.tsv'))==105
assert json.loads((D/'runtime.json').read_text())['bootstrap_valid']==10000
(D/'light_spec.json').write_text(json.dumps(spec,indent=2)+'\n')
for i,(m,o) in enumerate(zip(main,other)):
    if i: assert m['endpoint']==o['test']
    for k,k2 in [('n','n'),('df','df'),('estimate','beta'),('HC3_SE','se'),('lo','lo'),('hi','hi'),('p','p'),('p_Holm3','holm3')]+([] if i else [('partial_r','partial_r')]):
        assert math.isclose(float(m[k]),float(o[k2]),rel_tol=2e-8,abs_tol=1e-20),(k,k2,m[k],o[k2])
print('PASS: primary estimates, partial correlation, dfs, HC3 SE, 95% CI, P and Holm3 matched in R and Python')
