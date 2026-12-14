import csv,json,hashlib,math,pathlib,sys
from datetime import datetime,timezone
import numpy as np
from scipy.stats import norm,chi2
out=pathlib.Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\45_CKB_EAS_LD_sensitivity_20261209'); src=out.parent/'44_CKB_EAS_LD_audit_20261209'/'EAS_r2_0p01_exposure_priority'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest(); conf=json.loads((out/'jobs_all.json').read_text(encoding='utf8'))['jobs']; admission=json.loads((out/'admission_F.json').read_text(encoding='utf8'));fmap={x['job_id']:x for x in admission['rows']}; assert len(fmap)==len(conf) and set(fmap)=={x['job_id'] for x in conf}
res=[]; files={}
for i in range(1,4):
 p=out/'batches'/f'batch_{i:02}_results.json';d=json.loads(p.read_text(encoding='utf8')); assert d['complete'] and not d['any_failed'];res+=d['jobs'];files[p.name]=sha(p)
assert len(res)==len(conf) and {j['job_id'] for j in res}=={j['job_id'] for j in conf} and all(j['status']=='estimated_under_assumed_exposure_error_covariance' for j in res)
q=[]
for j in res:
 f=fmap[j['job_id']];terms=j['result']; actual={z['trait']:z['conditional_F'] for z in terms};assert set(actual)==set(f['terms']) and all(abs(actual[k]-f['F'][k])<1e-8 for k in actual)
 target=terms[0]; q.append(dict(job_id=j['job_id'],trait=target['trait'],n_iv=j['n_iv'],beta=target['beta'],se=target['se'],ci_low=target['CI_lower'],ci_high=target['CI_upper'],conditional_F=target['conditional_F'],min_conditional_F=f['min_F'],weak_any_exposure=f['weak'],Q=j['Qmin_tau0'],Q_p=j['Qmin_tau0_p'],warnings=str(j['warnings']),elapsed_s=j['elapsed_s']))
q.sort(key=lambda x:x['job_id'])
with (out/'qhet_all_settings.csv').open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(q[0]));w.writeheader();w.writerows(q)
freeze=json.loads((src/'selection_freeze_audit.json').read_text(encoding='utf8')); iv=[]
for g in freeze['group_summaries']:
 kind,trait=g['group'].split(':');p=pathlib.Path(g['output_path']);assert sha(p)==g['output_sha256'];d=list(csv.DictReader(p.open(encoding='utf-8-sig',newline=''))); names=[trait,'ApoB','Total_TG']+(['ApoA1'] if kind=='four' else []);X=np.array([[float(r['bx_'+a]) for a in names] for r in d]); y=np.array([float(r['by']) for r in d]); sy=np.array([float(r['sy']) for r in d]);n=len(y);w=1/sy**2
 def fit(x):
  k=x.shape[1];A=x.T@(w[:,None]*x);b=np.linalg.solve(A,x.T@(w*y)); Q=float(np.sum(w*(y-x@b)**2)); se=np.sqrt(np.diag(np.linalg.inv(A))*max(1.,Q/(n-k)));return b,se,Q
 b0,s0,q0=fit(X[:,:1]);b1,s1,q1=fit(X)
 iv.append(dict(group=g['group'],n=n,univ_beta=float(b0[0]),univ_se=float(s0[0]),univ_ci_low=float(b0[0]-1.95996398454*s0[0]),univ_ci_high=float(b0[0]+1.95996398454*s0[0]),univ_p=float(2*norm.sf(abs(b0[0]/s0[0]))),adjusted_beta=float(b1[0]),adjusted_se=float(s1[0]),adjusted_ci_low=float(b1[0]-1.95996398454*s1[0]),adjusted_ci_high=float(b1[0]+1.95996398454*s1[0]),adjusted_p=float(2*norm.sf(abs(b1[0]/s1[0]))),beta_difference=float(b1[0]-b0[0]),univ_Q=q0,adjusted_Q=q1))
with (out/'matched_ivw_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(iv[0]));w.writeheader();w.writerows(iv)
report={'status':'calculation_complete_independent_R_check_pending','time_utc':datetime.now(timezone.utc).isoformat(),'completed_qhet_jobs':len(q),'ivw_groups':len(iv),'weak_any_exposure_slots':sum(x['weak_any_exposure'] for x in q),'qhet_results_sha256':sha(out/'qhet_all_settings.csv'),'ivw_results_sha256':sha(out/'matched_ivw_comparison.csv'),'batch_files_sha256':files,'method':'EAS 1000G r2<0.01 within 10Mb; same SNP within each comparison; IVW through-origin weights 1/sy^2 with max(1,Q/df) scale; Q-het uses estimated exposure correlation and jackknife intervals.','interpretation':'Exploratory cross-ancestry outcome follow-up, EAS reference limited in size; exposure association errors conditioned on estimated covariance; European exposures; overlap assumed zero; conditional F is diagnostic not proof of causal identification.'}
(out/'aggregation_pending_audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf8');print(json.dumps(report,ensure_ascii=False,indent=2))
