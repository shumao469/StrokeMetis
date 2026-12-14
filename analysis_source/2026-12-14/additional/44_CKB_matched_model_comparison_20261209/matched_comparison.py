import csv,json,hashlib,math,sys,importlib.util
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
from scipy.stats import norm,chi2
ROOT=Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\43_CKB_I63_candidate_MR_20261209')
OUT=Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\44_CKB_matched_model_comparison_20261209')
TRAITS=['ApoB_by_ApoA1','HDL_C','L_VLDL_FC_pct','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct','S_VLDL_CE_pct','XS_VLDL_FC_pct']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
proto=json.loads((ROOT/'protocol.json').read_text(encoding='utf8'))
qrows=list(csv.DictReader((ROOT/'candidate_mvmr_primary_z0.5_holm9.csv').open(encoding='utf-8-sig',newline='')))
q={r['candidate']:r for r in qrows}
if set(q)!=set(TRAITS): raise ValueError('wrong candidate set')
rows=[]; inputs={}; errs=[]
for trait in TRAITS:
 p=ROOT/'inputs'/f'{trait}_EstBB_to_CKB_I63.csv'; inputs[trait]=sha(p)
 if inputs[trait]!=proto['matched_inputs'][trait]['sha256']: raise ValueError('input hash mismatch '+trait)
 d=list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
 if len(d)!=int(q[trait]['n_instruments']) or len({v['SNP'] for v in d})!=len(d): raise ValueError('tool mismatch '+trait)
 x=np.array([[float(v['bx_'+c]) for c in [trait,'ApoB','Total_TG']] for v in d]); y=np.array([float(v['by']) for v in d]); sy=np.array([float(v['sy']) for v in d]); sx=np.array([float(v['sx_'+trait]) for v in d]); w=1/sy**2;n=len(y)
 if not np.isfinite(x).all() or not np.isfinite(y).all() or not np.isfinite(sy).all() or (sy<=0).any() or np.linalg.matrix_rank(x)!=3: raise ValueError('invalid input')
 def fit(X):
  k=X.shape[1]; A=X.T@(w[:,None]*X); b=np.linalg.solve(A,X.T@(w*y)); resid=y-X@b; Q=float(np.sum(w*resid**2)); scale=max(1.,Q/(n-k)); se=np.sqrt(np.diag(np.linalg.inv(A))*scale); return b,se,Q,scale,float(chi2.sf(Q,n-k))
 b1,s1,q1,sc1,qp1=fit(x[:,:1]); b3,s3,q3,sc3,qp3=fit(x)
 bscalar=np.sum(w*x[:,0]*y)/np.sum(w*x[:,0]**2)
 if not np.isclose(b1[0],bscalar,rtol=1e-11,atol=1e-12):raise ValueError('scalar mismatch')
 def ci(b,se): return (b-1.959963984540054*se,b+1.959963984540054*se)
 l1,u1=ci(b1[0],s1[0]);l3,u3=ci(b3[0],s3[0]); qr=q[trait]; qbeta=float(qr['beta_candidate_logodds_per_exposure_unit']);qse=float(qr['se_candidate'])
 rows.append(dict(trait=trait,n_iv=n,univ_ivw_beta=float(b1[0]),univ_ivw_se=float(s1[0]),univ_ivw_ci_low=float(l1),univ_ivw_ci_high=float(u1),univ_ivw_p=float(2*norm.sf(abs(b1[0]/s1[0]))),univ_Q=q1,univ_Q_p=qp1,univ_scale=sc1,univ_f_mean=float(np.mean((x[:,0]/sx)**2)),univ_f_median=float(np.median((x[:,0]/sx)**2)),mvivw_beta=float(b3[0]),mvivw_se=float(s3[0]),mvivw_ci_low=float(l3),mvivw_ci_high=float(u3),mvivw_p=float(2*norm.sf(abs(b3[0]/s3[0]))),mvivw_Q=q3,mvivw_Q_p=qp3,mvivw_scale=sc3,mvivw_condition_number=float(np.linalg.cond((x/sy[:,None])/np.linalg.norm(x/sy[:,None],axis=0))),ivw_beta_shift=float(b3[0]-b1[0]),qhet_beta=qbeta,qhet_se=qse,qhet_ci_low=float(qr['ci95_lower']),qhet_ci_high=float(qr['ci95_upper']),qhet_conditional_F=float(qr['conditional_F_candidate']),direction_concordance_ivw=bool(b1[0]*b3[0]>0)))
with (OUT/'matched_univ_mvivw_qhet.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report={'created_utc':datetime.now(timezone.utc).isoformat(),'scope':'exploratory matched-instrument comparison for CKB I63; fixed set selected in EstBB by union of exposures','method':'Univariable and multivariable IVW both fit weighted regression through origin with outcome variance weights; multiplicative random-effects variance factor max(1,Q/(n-k)); Wald normal 95% intervals. Same candidate-specific SNP rows used for both. Q-het results imported from prior frozen primary covariance cutoff 0.5. IVW treats estimated SNP-exposure associations as fixed, while Q-het accounts for their standard errors with assumed exposure-error correlation. Q-het intervals use jackknife SE.','interpretation':'Candidate tools were selected jointly for candidate, ApoB and TG, so some instruments may be weak for the candidate exposure in the univariable comparison. SNP independence in the CKB East Asian ancestry population remains unverified; all estimates and standard errors are exploratory until LD admission. The same outcome sample is used across the two fits, so simple confidence interval overlap or differences do not supply a formal test of change. No population-level independent exposure replication is claimed.','n_traits':len(rows),'n_matched_iv_min':min(x['n_iv'] for x in rows),'n_matched_iv_max':max(x['n_iv'] for x in rows),'direction_concordant_univ_mvivw':sum(x['direction_concordance_ivw'] for x in rows),'candidate_input_sha256':inputs,'qhet_summary_sha256':sha(ROOT/'candidate_mvmr_primary_z0.5_holm9.csv'),'protocol_sha256':sha(ROOT/'protocol.json'),'output_sha256':sha(OUT/'matched_univ_mvivw_qhet.csv'),'status':'computed_and_input_audited_EAS_LD_pending','failures':errs}
(OUT/'audit_freeze.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf8')
print(json.dumps(report,indent=2,ensure_ascii=False))
for r in rows: print(r['trait'],r['n_iv'],round(r['univ_ivw_beta'],4),round(r['mvivw_beta'],4),round(r['qhet_beta'],4),'uvP',round(r['univ_ivw_p'],4),'mvP',round(r['mvivw_p'],4))
