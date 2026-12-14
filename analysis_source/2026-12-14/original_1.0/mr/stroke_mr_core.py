"""Small, pure, auditable summary MR functions; no individual prediction."""
import numpy as np
from scipy.stats import norm, chi2, t

VERSION='0.1.0'
def ivw(bx,by,sx,sy):
    bx,by,sx,sy=[np.asarray(v,dtype=float) for v in (bx,by,sx,sy)]
    if len(bx)==0:return {'n_iv':0,'method':'unavailable','beta':None,'se':None,'p':None}
    if not all(np.all(np.isfinite(v)) for v in (bx,by,sx,sy)) or np.any(sy<=0) or np.any(sx<=0) or np.any(bx==0):raise ValueError('Invalid harmonized MR inputs')
    n=len(bx);w=1/sy**2;den=np.sum(w*bx**2);b=np.sum(w*bx*by)/den
    q=np.sum(w*(by-b*bx)**2);scale=max(1.,q/(n-1)) if n>1 else 1.
    se=np.sqrt(scale/den); z=b/se
    return {'n_iv':n,'method':'IVW multiplicative random effects' if n>=2 else 'single-SNP Wald',
      'beta':float(b),'se':float(se),'p':float(2*norm.sf(abs(z))),
      'or':float(np.exp(np.clip(b,-700,700))), 'ci_lower':float(np.exp(np.clip(b-1.96*se,-700,700))), 'ci_upper':float(np.exp(np.clip(b+1.96*se,-700,700))),
      'Q':float(q) if n>1 else None,'Q_p':float(chi2.sf(q,n-1)) if n>1 else None,
      'I2':float(max(0,(q-(n-1))/q)) if q>0 and n>1 else 0. if n>1 else None,
      'F_min':float(np.min((bx/sx)**2)),'F_median':float(np.median((bx/sx)**2)),
      'max_weight_fraction':float(np.max(w*bx**2)/den)}

def weighted_median_value(values,weights):
    ix=np.argsort(values);v=np.asarray(values)[ix];w=np.asarray(weights)[ix]
    c=(np.cumsum(w)-w/2)/w.sum()
    return float(np.interp(.5,c,v))

def diagnostics(bx,by,sx,sy,bootstrap=0,seed=20260920):
    bx,by,sx,sy=[np.asarray(v,dtype=float) for v in (bx,by,sx,sy)]
    result={};n=len(bx)
    if n<3:return result
    sign=np.where(bx<0,-1,1);x=bx*sign;y=by*sign;w=1/sy**2
    X=np.column_stack([np.ones(n),x]);a=X.T@(w[:,None]*X)
    if np.linalg.cond(a)<1e12:
        cov=np.linalg.inv(a);coef=cov@(X.T@(w*y));q=np.sum(w*(y-X@coef)**2);se=np.sqrt(np.diag(cov)*max(1,q/(n-2)))
        result.update(egger_beta=float(coef[1]),egger_se=float(se[1]),egger_p=float(2*t.sf(abs(coef[1]/se[1]),n-2)),egger_intercept=float(coef[0]),egger_intercept_p=float(2*t.sf(abs(coef[0]/se[0]),n-2)))
    wx=1/sx**2;qx=np.sum(wx*(x-np.sum(wx*x)/sum(wx))**2)
    result['I2_GX']=float(max(0,(qx-(n-1))/qx)) if qx>0 else 0.
    weights=bx**2/sy**2;med=weighted_median_value(by/bx,weights)
    result['median_beta']=med
    if bootstrap:
        rng=np.random.default_rng(seed);a=rng.normal(bx,sx,(bootstrap,n));b=rng.normal(by,sy,(bootstrap,n))
        samples=[weighted_median_value(bi/ai,weights) for ai,bi in zip(a,b)]
        err=np.std(samples,ddof=1)
        result.update(median_se=float(err),median_p=float(2*norm.sf(abs(med/err))))
    estimates=[]
    for i in range(n):
        keep=np.arange(n)!=i;estimates.append(ivw(bx[keep],by[keep],sx[keep],sy[keep]))
    result['loo_beta_min']=min(v['beta'] for v in estimates);result['loo_beta_max']=max(v['beta'] for v in estimates)
    result['loo_direction_stable']=bool(result['loo_beta_min']*result['loo_beta_max']>0)
    return result

def bh_planned(pvalues,total):
    p=np.asarray(pvalues,dtype=float); valid=np.isfinite(p);a=np.where(valid,p,1.)
    if len(a)>total:raise ValueError('Multiplicity family smaller than tested rows')
    a=np.r_[a,np.ones(total-len(a))];ix=np.argsort(a);v=np.minimum.accumulate((a[ix]*total/np.arange(1,total+1))[::-1])[::-1]
    q=np.empty(total);q[ix]=np.minimum(v,1);return np.where(valid,q[:len(p)],np.nan)

def decode_bed(raw,n_samples):
    code=(np.frombuffer(raw,dtype=np.uint8)[:,None] >> np.array([0,2,4,6])) & 3
    return np.array([2.,np.nan,1.,0.])[code.ravel()[:n_samples]]
