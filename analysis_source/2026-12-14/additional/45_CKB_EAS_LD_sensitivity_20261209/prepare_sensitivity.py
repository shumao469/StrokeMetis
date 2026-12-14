import csv,json,hashlib,pathlib,numpy as np
from datetime import datetime,timezone
base=pathlib.Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202')
src=base/'44_CKB_EAS_LD_audit_20261209'/'EAS_r2_0p01_exposure_priority'; out=base/'45_CKB_EAS_LD_sensitivity_20261209'
freeze=json.loads((src/'selection_freeze_audit.json').read_text(encoding='utf8')); assert freeze['status']=='completed_frozen'
three=json.loads((base/'43_CKB_I63_candidate_MR_20261209'/'jobs_all.json').read_text(encoding='utf8'))['jobs']
four=json.loads(pathlib.Path(r'H:\卒中血液代谢\StrokeMetis_ApoA1_20261209\apoa1_42_estimates_30_matrices.json').read_text(encoding='utf8'))['matrices']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest=[]; jobs=[]; skipped=[]
for g in freeze['group_summaries']:
 kind,trait=g['group'].split(':');p=pathlib.Path(g['output_path']); assert p.parent==src and sha(p)==g['output_sha256'] and g['surviving_ld_violations']==0
 d=list(csv.DictReader(p.open(encoding='utf-8-sig',newline=''))); names=[trait,'ApoB','Total_TG']+(['ApoA1'] if kind=='four' else []); k=len(names)
 assert len(d)==g['retained_tools'] and len(d)>k+1 and len({r['SNP'] for r in d})==len(d)
 x=np.array([[float(r['bx_'+a]) for a in names] for r in d]); sx=np.array([[float(r['sx_'+a]) for a in names] for r in d]); y=np.array([float(r['by']) for r in d]);sy=np.array([float(r['sy']) for r in d]); assert np.isfinite(x).all() and np.isfinite(sx).all() and (sx>0).all() and np.isfinite(y).all() and np.isfinite(sy).all() and (sy>0).all() and np.linalg.matrix_rank(x)==k
 manifest.append({'group':g['group'],'n':len(d),'sha256':sha(p),'rank':int(np.linalg.matrix_rank(x))})
 for cut in [0.25,0.5,1.0]:
  if kind=='three':
   match=[j for j in three if j['job_id']==f'CKB_I63_{trait}_EstBB_z{cut:g}']; assert len(match)==1; m=match[0]['pcor']; assert match[0]['pcor_traits']==names
  else:
   match=[j for j in four if j['cohort']=='EstBB' and j['target']==trait and float(j['cut'])==cut]; assert len(match)==1; m=match[0]['matrix']; assert match[0]['traits']==names
  a=np.array(m,float); assert a.shape==(k,k) and np.isfinite(a).all() and np.allclose(a,a.T,atol=1e-10) and np.allclose(np.diag(a),1,atol=1e-10)
  ev=float(np.linalg.eigvalsh(a).min()); jid=f'EAS_{kind}_{trait}_z{cut:g}'
  if ev<=1e-10: skipped.append({'job_id':jid,'min_eigenvalue':ev,'reason':'nonpositive_covariance'}); continue
  jobs.append(dict(job_id=jid,input_csv='/mnt/h/'+p.as_posix()[3:],pcor=m,pcor_traits=names,covariance_label='estimated_weak_Z_exposure_error_correlation',ci_method='jackknife'))
assert len(manifest)==14 and len(jobs)+len(skipped)==42
(out/'jobs_all.json').write_text(json.dumps({'jobs':jobs},indent=2,ensure_ascii=False),encoding='utf8')
for i in range(3): (out/'batches'/f'batch_{i+1:02}_jobs.json').write_text(json.dumps({'jobs':jobs[i::3]},indent=2,ensure_ascii=False),encoding='utf8')
(out/'input_preflight.json').write_text(json.dumps({'status':'inputs_validated_F_pending','time_utc':datetime.now(timezone.utc).isoformat(),'groups':manifest,'expected_slots':42,'positive_definite_jobs':len(jobs),'skipped':skipped,'ld_selection_freeze_sha256':sha(src/'selection_freeze_audit.json'),'jobs_sha256':sha(out/'jobs_all.json'),'exposure_outcome_covariance':'assumed zero','interpretation':'cross-ancestry sensitivity, EAS reference sampling uncertainty; not independent exposure replication'},indent=2,ensure_ascii=False),encoding='utf8')
print('validated groups',len(manifest),'positive definite jobs',len(jobs),'skipped',len(skipped))
