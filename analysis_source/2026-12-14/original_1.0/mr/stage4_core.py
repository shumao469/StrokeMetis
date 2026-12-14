"""Pure calculations. Conventional methods, not a new inference algorithm."""
import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm,chi2

def coloc_abf(bx,sx,by,sy,p12=1e-5,sdy=1.):
    def lbf(b,s,prior):
        v=np.asarray(s)**2;r=prior**2/(prior**2+v)
        return .5*(np.log1p(-r)+r*(np.asarray(b)/s)**2)
    a=lbf(bx,sx,.15*sdy);b=lbf(by,sy,.20)
    prefix=np.logaddexp.accumulate(b);suffix=np.logaddexp.accumulate(b[::-1])[::-1]
    excluded=np.logaddexp(np.r_[-np.inf,prefix[:-1]],np.r_[suffix[1:],-np.inf])
    lab=logsumexp(a+b)
    logs=np.array([0.,np.log(1e-4)+logsumexp(a),np.log(1e-4)+logsumexp(b),np.log(1e-8)+logsumexp(a+excluded),np.log(p12)+lab])
    return np.exp(logs-logsumexp(logs)),np.exp(a+b-lab)

def mvivw(X,y,sy):
    X=np.asarray(X,float);y=np.asarray(y,float);sy=np.asarray(sy,float);n,k=X.shape
    assert n>k and np.isfinite(X).all() and np.all(sy>0)
    w=1/sy**2;A=X.T@(w[:,None]*X)
    if np.linalg.matrix_rank(A)!=k:raise ValueError('Rank deficient exposure matrix')
    cov=np.linalg.inv(A);b=cov@(X.T@(w*y));Q=np.sum(w*(y-X@b)**2);scale=max(1.,Q/(n-k));se=np.sqrt(np.diag(cov)*scale)
    # Scaled weighted design conditioning is comparable across models.
    Z=X/sy[:,None];Z=Z/np.linalg.norm(Z,axis=0)
    return dict(beta=b,se=se,p=2*norm.sf(abs(b/se)),Q=float(Q),Q_p=float(chi2.sf(Q,n-k)),n_iv=n,condition_number=float(np.linalg.cond(Z)),variance_inflation=scale)

def conditional_f(X,S,rho=0.):
    """Replicates MVMR::strength_mvmr, with explicitly assumed equicorrelation."""
    X=np.asarray(X,float);S=np.asarray(S,float);n,k=X.shape
    R=np.full((k,k),rho);np.fill_diagonal(R,1.)
    assert np.linalg.eigvalsh(R).min()>-1e-10
    if k==1:return np.mean((X/S)**2,axis=0)
    result=[]
    for j in range(k):
        other=[a for a in range(k) if a!=j];delta=np.linalg.lstsq(X[:,other],X[:,j],rcond=None)[0]
        contrast=np.zeros(k);contrast[j]=-1.;contrast[other]=delta
        T=S*contrast;var=np.einsum('ni,ij,nj->n',T,R,T)
        assert np.all(var>0)
        residual=X[:,j]-X[:,other]@delta
        result.append(np.mean(residual**2/var))
    return np.array(result)
