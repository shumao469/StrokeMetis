"""Bounded sequential validation/freeze workflow. Resume verifies frozen artifacts.
No paid access, figures, web edits, result-driven SNP deletion or allele flips.
"""
from pathlib import Path
import os,sys,json,hashlib,datetime,shutil,subprocess,threading,platform,ctypes
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path('E:/卒中血液代谢');PREV=ROOT/'独立遗传复制_20261007'
OUT=ROOT/'自动核验与多信号共定位_20261007';WORK=Path(__file__).resolve().parent
LOCK=threading.Lock()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def now():return datetime.datetime.now().isoformat()
def save(p,value):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);temp=p.with_suffix(p.suffix+'.writing')
 temp.write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8');os.replace(temp,p)
def state(stage,**kw):
 with LOCK:save(OUT/'pipeline_status.json',dict(updated_at=now(),pid=os.getpid(),stage=stage,**kw))
def frozen(stage):
 marker=OUT/'freezes'/f'{stage}.json'
 if not marker.exists():return False
 a=json.loads(marker.read_text(encoding='utf-8'))
 assert a['verification_passed']
 for r in a['files']:
  p=Path(r['path']);assert p.exists() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],f'Frozen artifact changed: {p}'
 return True
def freeze(stage,paths,verification):
 assert verification['passed'] is True
 marker=OUT/'freezes'/f'{stage}.json';assert not marker.exists()
 files=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(Path(p) for p in paths)) if p.is_file()]
 assert files
 save(marker,dict(stage=stage,frozen_at=now(),verification_passed=True,verification=verification,files=files))
 assert frozen(stage)
 print('FROZEN',stage,len(files),flush=True)
def init():
 OUT.mkdir(exist_ok=True);(OUT/'code').mkdir(exist_ok=True);(OUT/'freezes').mkdir(exist_ok=True);(OUT/'logs').mkdir(exist_ok=True)
 if frozen('01_replication_and_protocol'):return
 manifest=json.loads((PREV/'MVP_run_manifest.json').read_text(encoding='utf-8'))
 assert json.loads((PREV/'completion_status.json').read_text())['state']=='complete'
 for r in manifest['files']+manifest['code']:
  assert sha(Path(r['path']))==r['sha256'],f'Prior result/code changed: {r["path"]}'
 import pandas as pd
 check=pd.read_csv(PREV/'MVP_R_independent_crosschecks.csv');assert len(check)==34 and check.max_error.max()<1e-7
 regions=json.loads((ROOT/'卒中机制深化_20260921/audit/regions.json').read_text())
 config=dict(frozen_at=now(),scope='post-replication exploratory multi-signal follow-up; not entire-project preregistration',regions=regions,half_window_bp=500000,traits=['L_VLDL_FC_pct','S_VLDL_CE_pct','ApoB','Total_TG'],outcomes=['GIG_EUR_IS','MVP_FirstAIS_EUR'],matched_comparison='identical six-trait common SNP set and common LD orientation',L_grid=[10,20],LD_ridge_grid=[.02,.1],primary=dict(L=10,ridge=.02,p12=1e-5),p12_grid=[1e-6,1e-5,1e-4],p1=1e-4,p2=1e-4,max_iter=400,predefined_nonconvergence_retry_max_iter=1000,tolerance=.001,credible_set_coverage=.95,min_abs_corr=.5,external_LD_samples=503,exposure_INFO_min=.8,exposure_MAF_min=.01,reference_MAF_min=.01,reference_missingness_max=.05,canonical_effect_frequency_discordance_max=.15,diagnostic_gate=dict(rss_s_max=.2,max_suspect_fraction=.01,no_suspect_absZ_gt=6,original_qualified_lead_required=True,rule_status='conservative heuristic workflow safeguard, not validated universal cutoff'),failed_diagnostic_unit='freeze audit, skip downstream fine-mapping for that unit; never silently flip or drop variants to pass',no_credible_set='uninformative, not negative proof',model_at_capacity='sensitivity-only; no independent target certification',maximum_simultaneous_R_jobs=2,per_job_timeout_hours=6,phenotype_limitation='MVP associated incident definition includes AIS/TIA; narrower discovery IS endpoint differs',sample_overlap_limitation='EstBB/GIG discovery overlap remains; public summaries cannot audit all individual-level overlap',LD_limitations='external 503-person LD reference; regularization and diagnostic gating do not certify calibrated fine-mapping',no_figures_or_web_edits=True,no_patient_prediction_model=True,prior_manifest_sha256=sha(PREV/'MVP_run_manifest.json'),sources=['https://chr1swallace.github.io/coloc/articles/a06_SuSiE.html','https://stephenslab.github.io/susieR/reference/estimate_s_rss.html','https://stephenslab.github.io/susieR/reference/kriging_rss.html','https://www.cog-genomics.org/plink/1.9/formats#bed'])
 save(OUT/'frozen_protocol.json',config)
 files=[OUT/'frozen_protocol.json',PREV/'MVP_run_manifest.json']+[Path(r['path']) for r in manifest['files']]
 for name in ['stage7_pipeline.py','stage7_prepare.py','stage7_models.R','stage4_core.py','stroke_mr_core.py']:
  src=WORK/name;dst=OUT/'code'/name
  if dst.exists():assert sha(src)==sha(dst),'Unfrozen attempted code change needs a separate run directory'
  else:shutil.copy2(src,dst)
  files.append(dst)
 save(OUT/'runtime_environment.json',dict(python=platform.python_version(),python_executable=sys.executable,cwd=str(Path.cwd()),initialized_at=now()))
 files.append(OUT/'runtime_environment.json')
 freeze('01_replication_and_protocol',files,dict(passed=True,prior_independent_crosschecks=34,prior_manifest_files=len(manifest['files']),parameters_locked_before_new_model_outputs=True))
def rjob(mode,region):
 output_stage='03_diagnostics' if mode=='check' else '04_multisignal'
 target=OUT/output_stage/region;marker=target/'TECHNICAL_PASS'
 if marker.exists():return region
 log=OUT/'logs'/f'{mode}_{region}.log'
 path='/mnt/e/'+str(OUT.relative_to('E:/')).replace('\\','/')
 script=path+'/code/stage7_models.R'
 args=['wsl.exe','-d','Ubuntu-22.04','--','env','OPENBLAS_NUM_THREADS=1','OMP_NUM_THREADS=1','Rscript',script,path,mode,region]
 print('START_R',mode,region,flush=True)
 with log.open('wb') as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=21600)
 assert marker.exists(),f'Missing independent technical pass: {region}'
 print('PASS_R',mode,region,flush=True);return region
def run_jobs(mode,regions):
 with ThreadPoolExecutor(max_workers=2) as pool:
  futures={pool.submit(rjob,mode,r):r for r in regions}
  completed=[]
  for f in as_completed(futures):
   try:completed.append(f.result())
   except Exception:
    for other in futures:other.cancel()
    raise
   state('running_'+mode,completed_regions=completed,regions_total=len(regions))
def aggregate():
 import pandas as pd
 target=OUT/'05_evidence';target.mkdir(exist_ok=True)
 for folder,name,output in [('03_diagnostics','RSS_diagnostics.csv','all_RSS_diagnostics.csv'),('03_diagnostics','independent_crosschecks.csv','all_independent_crosschecks.csv'),('04_multisignal','fit_diagnostics.csv','all_fit_diagnostics.csv'),('04_multisignal','all_pair_status.csv','all_pair_status.csv'),('04_multisignal','all_signal_colocalizations.csv','all_signal_colocalizations.csv')]:
  tables=[pd.read_csv(p) for p in sorted((OUT/folder).glob('*/'+name))];assert len(tables)==4
  pd.concat(tables,ignore_index=True).to_csv(target/output,index=False)
 cross=pd.read_csv(target/'all_independent_crosschecks.csv');assert len(cross)==32 and cross.ABF_max_error.max()<1e-7 and cross.LD_spot_max_error.max()<1e-8
 diag=pd.read_csv(target/'all_RSS_diagnostics.csv');assert len(diag)==24
 fits=pd.read_csv(target/'all_fit_diagnostics.csv');assert len(fits)==96
 pairs=pd.read_csv(target/'all_pair_status.csv');assert len(pairs)==384
 signals=pd.read_csv(target/'all_signal_colocalizations.csv')
 if len(signals):
  numeric=signals[[f'PP.H{i}.abf' for i in range(5)]]
  assert numeric.notna().all().all() and (numeric.sum(axis=1)-1).abs().max()<1e-7
  signals[signals.L.eq(10)&signals.ridge.eq(.02)&signals.p12.eq(1e-5)].to_csv(target/'primary_all_signal_pairs.csv',index=False)
 summary=dict(completed_at=now(),independent_ABF_and_LD_crosschecks=32,RSS_units=24,RSS_gate_pass=int(diag.diagnostic_gate_pass.sum()),RSS_gate_failed=int((~diag.diagnostic_gate_pass).sum()),planned_fits=96,computed_fits=int(fits.converged.fillna(False).sum()),skipped_diagnostic_fits=int(fits.status.eq('skipped_failed_diagnostic_gate').sum()),no_credible_set_fits=int(fits.status.eq('uninformative_no_credible_set').sum()),at_capacity_fits=int(fits.at_capacity.fillna(False).sum()),dataset_pair_sensitivity_checks=384,signal_pair_rows=len(signals),inference_eligible_signal_rows=int(signals.inference_eligible.sum()) if len(signals) else 0,result_selection='all signal pairs retained; maximum H4 is not a sufficient replication or independent-target criterion',remaining_limitations=['external small LD reference','diagnostic cutoffs are heuristic','phenotype AIS/TIA versus IS differs','discovery sample overlap','no individual clinical prediction or intervention validation'],no_new_independent_causal_target_certification=True)
 save(target/'evidence_summary.json',summary)
 return summary
def run():
 init();state('01_frozen_preparing_shared_LD')
 if not frozen('02_shared_data_and_LD'):
  sys.path.insert(0,str(OUT/'code'));from stage7_prepare import run as prepare
  audit=prepare(OUT);assert len(audit)==4 and all(r['variants']>=200 for r in audit)
  freeze('02_shared_data_and_LD',(OUT/'02_inputs').rglob('*'),dict(passed=True,regions=4,allele_orientation_checked=True,independent_Pearson_and_BED_decode_checks=True,reference_samples=503))
 regions=[r['region_id'] for r in json.loads((OUT/'frozen_protocol.json').read_text(encoding='utf-8'))['regions']]
 if not frozen('03_independent_validation_and_RSS'):
  state('03_running_independent_validation_and_RSS');run_jobs('check',regions)
  import pandas as pd
  checks=pd.concat([pd.read_csv(OUT/'03_diagnostics'/r/'independent_crosschecks.csv') for r in regions]);assert len(checks)==32 and checks.ABF_max_error.max()<1e-7 and checks.LD_spot_max_error.max()<1e-8
  freeze('03_independent_validation_and_RSS',(OUT/'03_diagnostics').rglob('*'),dict(passed=True,independent_checks=32,scientific_gate_failures_preserved=True))
 if not frozen('04_multisignal_models'):
  state('04_running_multisignal_models');run_jobs('fit',regions)
  freeze('04_multisignal_models',(OUT/'04_multisignal').rglob('*'),dict(passed=True,regions=4,only_passed_diagnostic_units_fitted=True,convergence_required=True,capacity_flags_preserved=True,no_CS_recorded_as_uninformative=True))
 if not frozen('05_all_evidence'):
  state('05_aggregating_all_evidence');summary=aggregate()
  freeze('05_all_evidence',(OUT/'05_evidence').rglob('*'),dict(passed=True,**{k:summary[k] for k in ['independent_ABF_and_LD_crosschecks','planned_fits','dataset_pair_sensitivity_checks','RSS_gate_failed']}))
 for stage in ['01_replication_and_protocol','02_shared_data_and_LD','03_independent_validation_and_RSS','04_multisignal_models','05_all_evidence']:assert frozen(stage)
 state('complete',all_five_stages_verified_and_frozen=True,clinical_or_independent_target_certification=False)
 print('ALL_STAGES_VERIFIED_FROZEN',flush=True)
if __name__=='__main__':
 OUT.mkdir(exist_ok=True);lock=OUT/'RUNNING.lock'
 if lock.exists():
  previous=json.loads(lock.read_text());kernel=ctypes.windll.kernel32
  kernel.OpenProcess.restype=ctypes.c_void_p
  handle=kernel.OpenProcess(0x1000,False,int(previous['pid']))
  if handle:
   kernel.CloseHandle.argtypes=[ctypes.c_void_p];kernel.CloseHandle(handle)
   raise SystemExit('Existing workflow is active; refuse concurrent duplicate run')
  lock.unlink()  # Exact stale lock only, never an analysis artifact.
 fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
 with os.fdopen(fd,'w',encoding='utf-8') as f:json.dump(dict(pid=os.getpid(),started_at=now()),f)
 try:run()
 except Exception as e:
  OUT.mkdir(exist_ok=True);state('stopped_validation_or_computation_failure',error=repr(e),downstream_execution_stopped=True)
  raise
 finally:
  if lock.exists() and json.loads(lock.read_text())['pid']==os.getpid():lock.unlink()
