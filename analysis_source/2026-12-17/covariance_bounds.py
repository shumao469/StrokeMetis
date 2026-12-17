"""Sensitivity bounds for compatibility; no replacement covariance, stroke outcome or admissibility."""
import particle17 as p
import stress17 as st
import numpy as np, pandas as pd
from pathlib import Path
import sys,itertools
from scipy.optimize import brentq
delta=1.e-10
names=('candidate','particle','ApoB','Total_TG')
def matrix(cv):
    A=np.eye(4)
    for i,j in itertools.combinations(range(4),2): A[i,j]=A[j,i]=cv['r'+str(i+1)+str(j+1)]
    return A
def domain(M):
    C=M[2:,2:]-delta*np.eye(2)
    if np.linalg.eigvalsh(C)[0]<=0:return {}
    U=M[:2,2:]@np.linalg.solve(C,M[2:,:2])
    a,b=1-delta-np.diag(U)
    if min(a,b)<=0:return {}
    rad=np.sqrt(a*b)
    lo,hi=U[0,1]-rad,U[0,1]+rad
    inside=lo<M[0,1]<hi
    assert (inside==(np.linalg.eigvalsh(M)[0]>delta)) or abs(np.linalg.eigvalsh(M)[0]-delta)<1e-9
    chk=M.copy();chk[0,1]=chk[1,0]=(lo+hi)/2
    assert np.linalg.eigvalsh(chk)[0]>delta
    for x in (lo,hi):
        chk[0,1]=chk[1,0]=x
        assert abs(np.linalg.eigvalsh(chk)[0]-delta)<1e-9
    return dict(PD_lo=lo,PD_hi=hi,rho_inside=inside,gap=max(0.,lo-M[0,1],M[0,1]-hi))
def one(d,cv):
    M=matrix(cv)
    out=dict(id=cv['id'],cut=cv['z_threshold'],rho_observed=M[0,1])
    out.update(domain(M))
    if 'PD_lo' not in out:return {**out,'diagnostic':'fixed_five_incompatible'}
    lo,hi=max(-.99,out['PD_lo']),min(.99,out['PD_hi'])
    M[0,1]=M[1,0]=0
    if hi<=lo or np.max(abs(M-np.eye(4)))>.99:return {**out,'diagnostic':'boundary_or_no_interior'}
    X=d[['bx_'+t for t in names]].to_numpy()
    S=d[['sx_'+t for t in names]].to_numpy()
    if len(d)<=5 or np.linalg.matrix_rank(X)!=4:return {**out,'diagnostic':'rank_or_size'}
    assert np.all(S>0)
    # Values at open ends are interpreted as one-sided limits.
    left,right=lo,hi
    vals=[]
    for i,t in enumerate(names):
        b=np.delete(X,i,axis=1)
        coef=np.linalg.lstsq(b,X[:,i],rcond=None)[0]
        c=np.insert(coef,i,-1.0)
        W=S*c
        base=np.einsum('ij,jk,ik->i',W,M,W)
        slope=2*W[:,0]*W[:,1]
        sq=(X@c)**2/(len(X)-3)
        assert slope.min()>=0 or slope.max()<=0
        def value(x):
            denom=base+slope*x
            if (denom<=0).any(): raise ValueError('precision at domain limit')
            return float((sq/denom).sum())
        f0,f1=value(lo),value(hi)
        out['inf_F_'+t]=min(f0,f1);out['sup_F_'+t]=max(f0,f1)
        vals.append(value(.5*(lo+hi)))
        if max(f0,f1)<10:left=hi;right=lo
        elif min(f0,f1)<10:
            root=brentq(lambda z:value(z)-10,lo,hi,xtol=1e-13)
            if f1>f0:left=max(left,root)
            else:right=min(right,root)
    np.testing.assert_allclose(vals,p.checkF(d,{**dict(cv),'r12':.5*(lo+hi)})[0],rtol=1.e-7,atol=1e-7)
    if min(out['inf_F_'+k] for k in names)>=10:diag='all_interior_F10'
    elif left>right+1e-9:diag='no_common_F10'
    elif left<right-1e-9:
        assert min(p.checkF(d,{**dict(cv),'r12':(left+right)/2})[0])>10-1e-7
        diag='sensitive_to_rho'
    else:diag='boundary_indeterminate'
    return {**out,'diagnostic':diag}
def test():
    lookup=st.prepare('EstBB',True)[1]
    items=[]
    for a,b in p.src.PARTICLE.items():
        for t in p.cuts:
            tr=[a,b,'ApoB','Total_TG']
            cv={'r%d%d'%(i+1,j+1):lookup[st.pair(tr[i],tr[j],t)]['lambda_est'] for i,j in itertools.combinations(range(4),2)}
            items.append(dict(trait=a,particle=b,cut=t,rho_observed=cv['r12'],**domain(matrix(cv))))
    z=pd.DataFrame(items)
    assert len(z)==24 and (~z.rho_inside).sum()==5
    z.to_csv('archived_estbb_domain.csv',index=False)
    cv=pd.read_csv('testdata/covariance_scenarios.csv')
    z=pd.read_csv('testdata/conditional_F_48_slots.csv')
    assert len(z)==len(cv)==48
    for j,r in cv.iterrows():
        d=pd.read_csv('testdata/mvmr_input/'+r.id+'.csv')
        o=one(d,r)
        assert o['rho_inside']
        for name in names:
            f=z.iloc[j]['F_'+name]
            assert o['inf_F_'+name]-1e-7<f<o['sup_F_'+name]+1e-7
    x=np.eye(4)
    x[0,2:]=x[2:,0]=.96
    assert not domain(x)
    p.put('bounds_lock.json',dict(time=p.src.now(),preflight='48 synthetic matrices and 192 official F estimates, 24 archived matrices; positive and incompatible cases',scope='Post hoc only. Condition on five correlations. Strict PD of R-1e-10 I, then |rho|<=0.99. Project no matrix. Endpoints are limits. F10 intersection tests interior, ambiguous boundary separately. No imputation, outcome, uncertainty interval or admission.',sha256=p.manifest([Path(__file__),Path('archived_estbb_domain.csv'),Path('stress_lock.json'),Path('testdata/conditional_F_48_slots.csv')])))
    print('tested',len(cv))
def run():
    p.verify(p.read('bounds_lock.json')['sha256'])
    meta=p.read('diagnostic_archive.json');p.verify(meta['sha256'])
    df=pd.read_csv('covariance_scenarios.csv')
    assert len(df)==48 and not Path('rho_bounds.csv').exists()
    q=pd.DataFrame([one(pd.read_csv('mvmr_input/'+r.id+'.csv'),r) for _,r in df.iterrows()])
    assert len(q)==48 and not q.duplicated(['id','cut']).any()
    q.to_csv('rho_bounds.csv',index=False)
    assert pd.read_csv('rho_bounds.csv').shape==q.shape
    p.put('bounds_freeze.json',dict(time=p.src.now(),status='complete_frozen',sha256=p.manifest([Path('rho_bounds.csv'),Path('diagnostic_archive.json'),Path('bounds_lock.json')]),counts=q.diagnostic.value_counts().to_dict(),role='Descriptive mathematical sensitivity to r12. No gate changes or new effects.'))
if __name__=='__main__':
    p.src.set_low_priority()
    if sys.argv[1]=='test':test()
    elif sys.argv[1]=='run':run()

