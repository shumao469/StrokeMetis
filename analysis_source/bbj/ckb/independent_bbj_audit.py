from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import norm

root = Path('/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202')
out = root / '63_BBJ_independent_statistical_audit_20261214'
out.mkdir(exist_ok=True)
src61 = root / '61_BBJ_EAS_instruments_CKB_replication_20261211'
src57 = root / '57_BBJ_CKB_independent_replication_20261210/replication_v1/conditional_mvmr_v1'
d = pd.read_csv(src61 / 'BBJ_EAS_instrument_CKB_I63_harmonized_variants.csv')
saved = pd.read_csv(src61 / 'BBJ_EAS_instrument_CKB_I63_results.csv').set_index('trait')
rows=[]
for trait, g in d.groupby('trait',sort=True):
    x=g.beta_BBJ.to_numpy(); y=g.beta_CKB_I63.to_numpy(); sy=g.se_CKB_I63.to_numpy(); sx=g.se_BBJ.to_numpy()
    w=1/sy**2; den=np.sum(w*x*x); b=np.sum(w*x*y)/den
    q=np.sum(w*(y-b*x)**2); se=np.sqrt(max(1,q/(len(g)-1))/den)
    p=2*norm.sf(abs(b/se)); lo=b-norm.ppf(.975)*se; hi=b+norm.ppf(.975)*se
    rows.append(dict(trait=trait,n=len(g),beta=b,se=se,q=q,p=p,OR=np.exp(b),OR95_low=np.exp(lo),OR95_high=np.exp(hi),meanF=np.mean((x/sx)**2),minF=np.min((x/sx)**2),duplicate_fullkeys=int(g.duplicated(['chr37','pos37','ea','oa']).sum()), invalid_eaf=int(((g.eaf_BBJ<=0)|(g.eaf_BBJ>=1)|(g.eaf_CKB_aligned<=0)|(g.eaf_CKB_aligned>=1)).sum())))
z=pd.DataFrame(rows).sort_values('p'); z['holm']=np.minimum(1,np.maximum.accumulate(z.p.to_numpy()*np.arange(len(z),0,-1))); z=z.set_index('trait')
cols={'n':'BBJ_CKB_exact_n','beta':'beta_IVW_multiplicative_random_effects','se':'se','q':'Q','p':'p','OR':'OR','OR95_low':'OR95_low','OR95_high':'OR95_high','meanF':'mean_F_BBJ','minF':'minimum_F_BBJ','holm':'holm_9'}
diff={c:float(np.max(np.abs(z[c]-saved[s]))) for c,s in cols.items()}
z.reset_index().to_csv(out/'independent_ivw_recalculation.csv',index=False)
frozen=pd.read_csv(src57/'conditional_F_slots.csv'); cov=pd.read_csv(src57/'covariance_scenarios.csv')
frows=[]
for _,c in cov.iterrows():
    dat=pd.read_csv(src57/'inputs'/f"{c.trait}.csv")
    X=dat[['bx_candidate','bx_ApoB','bx_Total_TG']].to_numpy(); S=dat[['sx_candidate','sx_ApoB','sx_Total_TG']].to_numpy()
    R=np.array([[c[f'r{i}{j}'] for j in (1,2,3)] for i in (1,2,3)]); fs=[]
    for i in range(3):
        others=[j for j in range(3) if j!=i]; delta=np.linalg.lstsq(X[:,others],X[:,i],rcond=None)[0]; coeff=np.zeros(3); coeff[others]=delta; coeff[i]=-1
        v=np.einsum('ni,ij,nj->n', S*coeff,R,S*coeff)
        fs.append(np.sum((X[:,i]-X[:,others]@delta)**2/v)/(len(X)-3+1))
    frows.append(dict(trait=c.trait,z_threshold=c.z_threshold,n=len(X),F_candidate=fs[0],F_ApoB=fs[1],F_Total_TG=fs[2],min_eig=float(np.linalg.eigvalsh(R).min()),rank=int(np.linalg.matrix_rank(X))))
f=pd.DataFrame(frows).sort_values(['trait','z_threshold']); ff=f.merge(frozen,on=['trait','z_threshold'],suffixes=('_recalc','_frozen'))
fdiff={k:float(np.max(np.abs(ff[k+'_recalc']-ff[k+'_frozen']))) for k in ('F_candidate','F_ApoB','F_Total_TG')}
f.to_csv(out/'independent_conditional_F_recalculation.csv',index=False)
qhet=pd.read_csv(src57/'qhet_effects.csv')
result={'analysis61':{'n_traits':len(z),'n_variants':len(d),'max_absolute_differences':diff,'all_9_intervals_include_one':bool(((z.OR95_low<=1)&(z.OR95_high>=1)).all()),'holm_passes':int((z.holm<.05).sum()),'duplicate_fullkeys':int(z.duplicate_fullkeys.sum()),'invalid_eaf':int(z.invalid_eaf.sum()),'status':'PASS_recalculation_only' if max(diff.values())<1e-8 else 'FAIL_recalculation'},'analysis57':{'F_slots':len(f),'n_traits':int(f.trait.nunique()),'max_F_differences':fdiff,'covariance_positive_definite_all':bool((f.min_eig>1e-10).all()),'all_rank_3':bool((f['rank']==3).all()),'admitted_all_3':int(f.assign(passed=f[['F_candidate','F_ApoB','F_Total_TG']].ge(10).all(axis=1)).groupby('trait').passed.all().sum()),'qhet_point_rows':len(qhet),'no_primary_ci':int(qhet.se_jackknife.notna().sum())==0,'status':'PASS_F_recalculation_only' if max(fdiff.values())<1e-7 else 'FAIL_F_recalculation'},'not_verified':['raw cohort overlap and eligibility','full genome coordinates and clumping independently','global optimality or optimizer convergence in 57 Qhet','true covariance, biological instrument validity and pleiotropy','external statistician independent adjudication']}
paths=[src61/'protocol.json',src61/'BBJ_EAS_instrument_CKB_I63_harmonized_variants.csv',src61/'BBJ_EAS_instrument_CKB_I63_results.csv',src57/'conditional_F_slots.csv',src57/'covariance_scenarios.csv',src57/'qhet_effects.csv']
result['source_hashes']={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
(out/'independent_audit.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf8')
print(json.dumps(result,indent=2,ensure_ascii=False))
