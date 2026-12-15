"""Independent read-only verification of revision 9 patient post hoc analyses.
Run from the project (or extracted archive) root. Uses relative paths.
Requires NumPy, pandas and SciPy. Uses neither R fitting code nor R fit parameters.
"""
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
import pandas as pd
import scipy
from scipy.stats import f, t

base = Path('analysis/jmcc_revision9/stats')
ecm = Path('analysis/ecm_followup')
def read(path): return pd.read_csv(path, sep='\t', float_precision='round_trip')
def inputs():
    for line in (base/'inputs.sha256').read_text().splitlines():
        digest, p = line.split(maxsplit=1)
        assert sha256(Path(p).read_bytes()).hexdigest()==digest, p
    lv,rv = [read(ecm/f'1_{k}.tsv') for k in ('LV','RV')]
    for frame,counts in [(lv,dict(NF=136,ICM=95,DCM=82)),(rv,dict(TOF=22,NH=4))]:
        assert frame.group.value_counts().to_dict()==counts
        assert len(frame)==sum(counts.values())==frame['sample'].nunique()
        assert np.isfinite(frame[['shared','target']].values).all()
    assert rv.donor_unit.nunique()==len(rv) and rv.chamber.eq('RV').all()
    return lv,rv

def pairs(df, group):
    return df.loc[df.group==group, ['shared','target']].to_numpy()
def centered(x): return x - x.mean(axis=-2,keepdims=True)
def correlation(subsets):
    X=np.concatenate([centered(z) for z in subsets],axis=-2)
    x,y=X[...,0],X[...,1]
    return np.sum(x*y,axis=-1)/np.sqrt(np.sum(x*x,axis=-1)*np.sum(y*y,axis=-1))

def analyse(lv,rv):
    nf,icm,dcm=[pairs(lv,key) for key in ['NF','ICM','DCM']]
    tof=pairs(rv,'TOF')
    groups={'LV_patients':[dcm,icm],'TOF':[tof],'NF':[nf],'ICM':[icm],'DCM':[dcm]}
    rs={}; ps=[]; stats=[]
    for key,z in groups.items():
        r=correlation(z)
        rs[key]=r
        print(key,len(np.concatenate(z)),'r',r)
        if key in ('LV_patients','TOF'):
            df=sum(len(a) for a in z)-len(z)-1
            u=r*np.sqrt(df/((1-r)*(1+r)))
            stats.append(u)
            ps.append(2*t.sf(abs(u),df))
            print('  t,df,p',u,df,ps[-1])
    # Equivalent independent lines by stratum. For each one, the HC3
    # covariance of the slope is a scalar sum with leverage from that line.
    slopes=[]; variances=[]
    for z in [nf,icm,dcm]:
        x,y=centered(z).T
        s=x@x
        b=(x@y)/s
        h=1/len(z)+(x*x)/s
        slopes.append(b)
        variances.append(np.sum(((y-b*x)*x/(1-h)/s)**2))
    C=np.array([[1,-1,0],[0,1,-1.]])
    dif=C@slopes
    F=dif@np.linalg.solve(C@np.diag(variances)@C.T,dif)/2
    ps.append(f.sf(F,2,len(lv)-6))
    stats.append(F)
    print('Interaction F(2,307),p',F,ps[-1])
    order=np.argsort(ps)
    holm=np.minimum(1,np.maximum.accumulate(np.sort(ps)*[3,2,1]))[np.argsort(order)]
    print('Holm (LV patients, TOF patients, LV interaction)',holm.tolist())
    return groups,rs,np.array(stats),np.array(ps),holm


def exact_bootstrap(groups):
    """Replay R's MT seed expansion + 16-bit rejection sampler independently."""
    seed=20261215
    def advance():
        nonlocal seed
        seed=(69069*seed+1) & 0xffffffff
        return seed
    for _ in range(51):advance()
    state=np.array([advance() for _ in range(624)],dtype=np.uint32)
    random=np.random.RandomState()
    random.set_state(('MT19937',state,624,0,0.0))
    def indices(k):
        # Inputs have 22 to 136 individuals in each resampled stratum.
        need=k*10000
        collected=[]
        mask=(1<<(k-1).bit_length())-1
        while need:
            trial=(random.randint(0,2**32,size=need,dtype=np.uint32)>>16)&mask
            keep=trial[trial<k]
            collected.append(keep)
            need-=len(keep)
        return np.concatenate(collected).reshape((10000,k),order='F')
    out=[]
    for name,rows in groups.items():
        simulated=correlation([z[indices(len(z))] for z in rows])
        assert np.isfinite(simulated).all()
        bounds=np.percentile(simulated,[2.5,97.5])
        print(name,'bootstrap CI',bounds)
        out.append(bounds)
    return np.array(out)

def source(lv,rv):
    # Optional local provenance check for the upstream expression inputs.
    genes=read('analysis/wgcna_ECM_module_overlap_shared_genes.tsv').gene.tolist()
    assert len(set(genes))==len(genes)==11 and 'C1QTNF9' not in genes
    for df,labels,matrix in [(lv,'analysis/GSE57338_M3_excl_C1QTNF9_eigengene_samples.tsv','analysis/GSE57338_gene_matrix.tsv'),
                           (rv,'analysis/GSE36761_sample_provenance_corrected.tsv','data/processed/GSE36761_log2_matrix.tsv')]:
        ids=df['sample'].tolist()
        meta=read(labels)
        if 'chamber' in meta:
            meta=meta[meta.chamber=='RV']
            assert (meta.set_index('sample').loc[ids].donor_unit.values==df.donor_unit.values).all()
        assert set(ids)==set(meta['sample']) and len(meta)==len(df)
        assert (meta.set_index('sample').loc[ids].group.values==df.group.values).all()
        with open(matrix) as fh:
            keys=fh.readline().rstrip().split('\t')[1:]
            cols=[keys.index(s) for s in ids]
            rows={}
            for row in fh:
                k,_,v=row.partition('\t')
                if k in genes or k=='C1QTNF9':
                    assert k not in rows
                    rows[k]=np.asarray(v.split('\t'),dtype=float)[cols]
        raw=np.stack([rows[g] for g in genes],axis=0)
        score=((raw-raw.mean(axis=1,keepdims=True))/raw.std(axis=1,ddof=1,keepdims=True)).mean(axis=0)
        for k,x in [('shared',score),('target',rows['C1QTNF9'])]:
            err=np.max(np.abs(x-df[k].values))
            print(matrix,k,'maximum absolute discrepancy',err)
            assert err < 1e-11

if __name__=='__main__':
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'pandas',pd.__version__,'SciPy',scipy.__version__)
    lv,rv=inputs()
    groups,rs,stat,p,holm=analyse(lv,rv)
    cor=read(base/'correlations.tsv')
    tests=read(base/'tests.tsv')
    assert list(cor.group)==list(groups)
    assert list(cor.n)==[177,22,136,95,82]
    assert list(tests.test)==['LV_patients','TOF','LV_slope_interaction']
    assert list(tests.df2)==[174,20,307] and tests.df1.iloc[-1]==2
    for got,ref in [(cor.r,list(rs.values())),(tests.P,p),(tests.statistic,stat),(tests.Holm,holm)]:
        np.testing.assert_allclose(got,ref,rtol=0,atol=1e-12)
    print('PASS five correlations, t tests, HC3 F and Holm')
    assert (cor.valid==10000).all() and (cor.undefined==0).all()
    ci=exact_bootstrap(groups)
    np.testing.assert_allclose(ci,cor[['lo','hi']],rtol=0,atol=1e-12)
    print('PASS exact R-seed replay and all five intervals')
    if '--source' in sys.argv:
        source(lv,rv)
        print('PASS group labels, target and fixed 11-gene score in both full cohorts')
