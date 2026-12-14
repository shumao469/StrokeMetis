import csv, hashlib, json, pathlib, math, datetime
root=pathlib.Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\45_CKB_optimizer_diagnostics_20261209')
src=pathlib.Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\43_CKB_I63_candidate_MR_20261209')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
d=json.loads((root/'optimizer_diagnostics.json').read_text(encoding='utf-8'))
expected=json.loads((src/'jobs_all.json').read_text(encoding='utf-8'))['jobs']; exp={x['job_id'] for x in expected}; jobs=d['jobs']; ids=[j['job_id'] for j in jobs]
assert len(ids)==27 and len(set(ids))==27 and set(ids)==exp
labels=['ivw','zero','negative_ivw','half_ivw','double_ivw']; rows=[]; calls=0; maxabs=0; ivwdiff=0
for j in jobs:
 assert 'attempts' in j and len(j['attempts'])==5 and [a['start_label'] for a in j['attempts']]==labels
 for a in j['attempts']:
  assert a['status']=='completed' and len(a['coefficient'])==3 and len(a['start'])==3 and all(math.isfinite(x) for x in a['coefficient'])
  diff=max(abs(a-b) for a,b in zip(a['coefficient'],j['original_beta']))
  if a['start_label']=='ivw': ivwdiff=max(ivwdiff,diff)
  maxabs=max(maxabs,diff); calls+=len(a['calls'])
  rows.append(dict(job_id=j['job_id'],start_label=a['start_label'],start=json.dumps(a['start']),tau2=a['tau2'],objective=a['objective'],final_convergence=a['final_convergence'],all_optimizer_calls_converged=a['all_optimizer_calls_converged'],optimizer_calls=len(a['calls']),max_abs_coefficient_difference_from_original=diff,coefficients=json.dumps(a['coefficient'])))
assert len(rows)==135
with (root/'optimizer_model_start_summary.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report={'status':'completed_frozen','date_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'jobs':27,'attempts':len(rows),'per_model_fixed_starts':labels,'optimizer_calls':calls,'nonzero_final_convergence':sum(r['final_convergence']!=0 for r in rows),'attempts_with_any_nonzero_convergence':sum(not r['all_optimizer_calls_converged'] for r in rows),'maximum_absolute_coefficient_difference_any_start_vs_original':maxabs,'maximum_absolute_coefficient_difference_ivw_start_vs_original':ivwdiff,'tau_nonzero_attempts':sum(r['tau2']>0 for r in rows),'interpretation':'Point estimate diagnostic only. The official BFGS Q-minimisation and tau2 search were recreated at five fixed starting points. No proof of global optimality. This audit did not examine convergence of leave-one-out fits used in jackknife standard errors and does not resolve LD or covariance uncertainty. No significance-based selection or replacement of the frozen original estimates.', 'files_sha256':{str(p):sha(p) for p in [root/'audit_optimizer.R',root/'optimizer_diagnostics.json',root/'optimizer_model_start_summary.csv',src/'jobs_all.json']}}
(root/'optimizer_freeze_audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(report,indent=2,ensure_ascii=False))
