"""Outcome-free, chromosome-deletion diagnostic. Uses unmodified likelihood, never edits admission."""
import sys, itertools
from pathlib import Path
import particle17 as p
import numpy as np, pandas as pd
from collections import defaultdict
stat=p.stat
def pair(a,b,t):return (*sorted((a,b)),float(t))
def test_sources():
    b=p.src.BASE_LAMBDA.parent
    for co,tag in zip(p.C,['EstBB_verified_reuse','UKBB_null_statistics']):
        path=b/f'{co}_null_Z_chromosome_statistics.json'
        meta=b/'freezes'/(tag+'.json')
        assert [r['sha256'] for r in p.read(meta)['files'] if Path(r['path'])==path]==[p.sha(path)]
        yield path
def eigen(traits,v,t):
    A=np.eye(4)
    for i,j in itertools.combinations(range(4),2):
        A[i,j]=A[j,i]=v[pair(traits[i],traits[j],t)]
    e=np.linalg.eigvalsh(A)[0]
    assert (e>1e-10)==bool(np.all(np.linalg.eigvals(A)>1e-10))
    return e,np.max(np.abs(A-np.eye(4)))
def prepare(co,pre=False):
    b=p.src.BASE_LAMBDA.parent
    src=list(test_sources())[p.C.index(co)]
    rows=p.read(src)['rows']+p.read('backup/EstBB_null_Z_chromosome_statistics.json' if pre else co+'_stats.json')['rows']
    lookup={}
    for r in [r for r in p.read(p.src.BASE_LAMBDA)['rows'] if r['cohort']==co]+p.read('backup/EstBB_new_particle_lambda_estimates.json' if pre else co+'_lambda.json')['rows']:
        k=pair(r['trait1'],r['trait2'],r['z_threshold'])
        assert k not in lookup
        lookup[k]=r
    mats=defaultdict(dict)
    for r in rows:
        k=pair(r['trait1'],r['trait2'],r['z_threshold'])
        ch=int(r['chromosome'])
        assert ch not in mats[k]
        mats[k][ch]=[r[c] for c in ['n','A','B','C']]
    assert len(lookup)==117 and set(lookup)==set(mats)
    for k,m in mats.items():
        assert set(m)==set(range(1,23))
        assert sum(z[0] for z in m.values())==lookup[k]['n_null']
    return {k:np.array([m[i] for i in range(1,23)]) for k,m in mats.items()},lookup
def rows(co,vals,ch):
    for tr,pt in p.src.PARTICLE.items():
        for t in p.cuts:
            e,m=eigen([tr,pt,'ApoB','Total_TG'],vals,t)
            yield dict(cohort=co,trait=tr,particle=pt,cut=t,omitted_chromosome=ch,min_eigenvalue=e,PD=e>1.e-10,max_abs_rho=m,boundary=m>.99)
def preflight():
    mats,lookup=prepare('EstBB',True)
    v={k:q['lambda_est'] for k,q in lookup.items()}
    z=pd.DataFrame(rows('EstBB',v,0))
    assert len(z)==24
    for k in list(mats)[::15]:
        n,A,B,C=mats[k].sum(0)
        assert abs(stat.estimate(int(n),A,B,C,k[2],80)-v[k])<1e-5
    z.to_csv('archived_EstBB_matrix_audit.csv',index=False)
    print(z.loc[~z.PD | z.boundary,['trait','cut','min_eigenvalue','max_abs_rho']])
    p.put('stress_lock.json',dict(time=p.src.now(),sha256=p.manifest([Path(__file__),Path('protocol.json'),Path('archived_EstBB_matrix_audit.csv'),*test_sources()]),scope='Post hoc, outcome-free. Full and leave-one-autosome-out refit of all 117 pairwise likelihoods per cohort. Report eigenvalue, boundary and numerical stability for all 24 matrices. Omissions do not modify gates or estimate confidence intervals. No positive definite projection or outcome estimation.'))
def run(co):
    assert co in p.C
    p.verify(p.read('stress_lock.json')['sha256'])
    data=p.read(co+'_freeze.json')
    assert data['status']=='verified' and data['raw_sha256_matches']==16
    p.verify(data['sha256'])
    sub=Path('covariance_influence_'+co)
    sub.mkdir()
    mats,lookup=prepare(co)
    out=[];allfit=[]
    for ch in range(23):
        v={}
        for k,m in mats.items():
            n,A,B,C=m.sum(0) if not ch else np.delete(m,ch-1,axis=0).sum(0)
            x,y=[stat.estimate(int(n),A,B,C,k[2],o) for o in (80,120)]
            assert abs(x-y)<1e-5
            if not ch:assert abs(x-lookup[k]['lambda_est'])<1e-5
            v[k]=x
            allfit.append(dict(trait1=k[0],trait2=k[1],cut=k[2],omitted_chromosome=ch,n=int(n),rho=x,order_delta=abs(x-y)))
        out.extend(rows(co,v,ch))
        print(co,ch,flush=True)
    D=pd.DataFrame(out);A=pd.DataFrame(allfit)
    assert len(D)==24*23 and len(A)==117*23
    z=D[D.omitted_chromosome==0].copy()
    short=[]
    for _,r in z.iterrows():
        a=D[(D.trait==r.trait)&(D.cut==r.cut)&(D.omitted_chromosome>0)]
        assert len(a)==22
        short.append(dict(trait=r.trait,cut=r.cut,original_PD=r.PD,original_min_eigen=r.min_eigenvalue,original_boundary=r.boundary,omissions_PD=int(a.PD.sum()),omissions_boundary=int(a.boundary.sum()),min_eigen=a.min_eigenvalue.min(),max_eigen=a.min_eigenvalue.max(),omissions_PD_switch=int((a.PD!=r.PD).sum())))
    s=pd.DataFrame(short)
    for tab,fn in [(D,'matrices.csv'),(A,'correlations.csv'),(s,'influence_summary.csv')]:
        tab.to_csv(sub/fn,index=False)
        assert pd.read_csv(sub/fn).shape==tab.shape
    p.verify(p.read('stress_lock.json')['sha256'])
    p.put(sub/'freeze.json',dict(time=p.src.now(),status='complete_frozen',cohort=co,input_freeze=p.sha(co+'_freeze.json'),sha256={k.name:p.sha(k) for k in sub.glob('*.csv')},non_PD=int((~s.original_PD).sum()),boundary=int(s.original_boundary.sum()),switches=int((s.omissions_PD_switch>0).sum()),omission_matrices=528))
if __name__=='__main__':
    p.src.set_low_priority()
    if sys.argv[1]=='test':preflight()
    else:run(sys.argv[1])

