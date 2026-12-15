"""Read only study labels, column names, lists, and public sample codes. No expression model."""
from pathlib import Path
from collections import Counter
import csv,gzip,hashlib,json,re
out=Path(__file__).resolve().parent
root=out.parents[1]
F='analysis/new_figure_feasibility/'
B=F+'gse345645_deseq2/GSE345645_'
hashes={}
def src(rel):
    p=root/rel
    hashes[rel]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p
def records(rel):
    with src(rel).open() as h:
        yield from csv.DictReader(h,delimiter='\t')
shared=[v['gene'] for v in records('analysis/jmcc_recheck/membership.tsv')]
assert len(shared)==len(set(shared))==11 and 'C1QTNF9' not in shared
assert set(shared)=={v['gene'] for v in records('analysis/wgcna_ECM_module_overlap_shared_genes.tsv')}
genes=shared+['C1QTNF9']
checks={}
for c in ['RVF_vs_pRV','RVF_vs_NF','pRV_vs_NF']:
    counts=Counter(r['gene'] for r in records(B+c+'_full.tsv'))
    checks[c]=[counts.get(g,0) for g in genes]
    assert checks[c]==[1]*12
bad=set(src('analysis/jmcc_recheck/nonconverged.txt').read_text().splitlines())
assert len(bad)==694
with (out/'gene_check.tsv').open('w') as h:
    w=csv.writer(h,delimiter='\t')
    w.writerow(['gene','role',*checks.keys(),'on_beta_nonconvergence_list'])
    for i,g in enumerate(genes):
        w.writerow([g,'target' if i==11 else 'shared',*[v[i] for v in checks.values()],g in bad])
rv=list(records(B+'coldata.tsv'))
lv=list(records('data/processed/GSE57338_titles.tsv'))
left={r['sample'].split()[0]:r['sample'].split(' ',1)[1] for r in lv}
right={r['sample_name']:r['category'] for r in rv}
assert len(left)==len(lv)==313 and len(right)==len(rv)==142
assert all(re.fullmatch('[CP][0-9]{5}',x) for x in left)
assert all(re.fullmatch('P[0-9]{5}',x) for x in right)
assert all(all(r['SV'+str(i)] not in ('','NA') for i in range(1,22)) for r in rv)
with gzip.open(src(F+'GSE345645_series_matrix.txt.gz'),'rt') as f:
    rows=[r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ('!Sample_title','!Sample_characteristics_ch1')]
titles,tissue,status,rin,pool,run=rows
assert len(titles)==len(set(titles))==142
assert set(titles)=={r['title'] for r in rv}=={'RV_'+k+'_'+v for k,v in right.items()}
assert all(t.split('_')[-1]==s.split(': ')[-1] for t,s in zip(titles,status))
matches=set(left)&set(right)
assert len(matches)==9
sn=list(records('analysis/external_validation/GSE345646/results/included_sample_metadata.tsv'))
single={'P'+r['donor'].zfill(5):r['group'] for r in sn}
assert len(single)==len(sn)==11 and all(right[k]==v for k,v in single.items())
markers={r['HUGO symbols'] for r in records('data/aux/MCPcounter_genes.txt') if r['Cell population']=='Fibroblasts'}
assert len(markers)==8 and markers=={r['gene'] for r in records('analysis/major_revision/mcp_counter_check/marker_coverage.tsv') if r['cell_type']=='Fibroblasts' and r['present']=='TRUE'}
assert not markers.intersection(genes)
audit=dict(study_codes='Match whole RV sample_name to LV first whitespace-delimited token, case sensitive. No subject identity inferred.',
           LV_unique_codes=len(left),RV_by_group=Counter(right.values()),exact_code_matches=len(matches),
           exact_by_RV_label=Counter(right[k] for k in matches),exact_by_LV_label=Counter(left[k] for k in matches),
           after_code_exclusion=Counter(right[k] for k in set(right)-matches),
           single_nucleus_also_in_RV=len(single),single_nucleus_matching_LV_code=len(single.keys()&matches),
           library_pool_counts=sorted(Counter(pool).values()),run_counts=sorted(Counter(run).values()),
           shared_symbols=len(shared),SV_columns=21,matched_list_failed_DESeq2_convergence=sorted(set(genes)&bad),
           fibroblast_markers=sorted(markers),fibroblast_marker_overlap_with_shared=sorted(set(shared)&markers))
doc=json.dumps(audit,indent=2,sort_keys=True)
(out/'audit.json').write_text(doc+'\n')
(out/'audit_inputs.sha256').write_text(''.join(hashes[k]+'  '+k+'\n' for k in sorted(hashes)))
print(doc)
