"""One-shot gated four-exposure sensitivity, original MVMR wrapper."""
import os,sys,json,time,hashlib,traceback,subprocess,math
from pathlib import Path
from datetime import datetime
import psutil,numpy as np
ROOT=Path('H:/卒中血液代谢/StrokeMetis_ApoA1_20261209')
OUT=ROOT/'mvmr_four_exposure_recovery_20261209'
PREP=ROOT/'four_exposure_full_union'
CHR=ROOT/'covariance_chr_uncertainty_20261209'
MATRIX=ROOT/'apoa1_42_estimates_30_matrices.json'
WRAPPER=Path('H:/卒中血液代谢/机制深化_20261102/code/stageE_qhet_batch.R')
LIB=WRAPPER.parent/'official_MVMR_0.4.9/R'
traits=('HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(n,obj):
 p=OUT/n;t=p.with_suffix(p.suffix+'.tmp')
 with t.open('w',encoding='utf8') as f:json.dump(obj,f,indent=2,ensure_ascii=False,allow_nan=False)
 os.replace(t,p)
def now():return datetime.now().astimezone().isoformat()
def linux(p):
 p=Path(p).resolve()
 return '/mnt/'+p.drive[0].lower()+p.as_posix()[2:]
def identity():return {'pid':os.getpid(),'process_create_time':psutil.Process(os.getpid()).create_time()}
def status(state,**v):save('status.json',dict(updated_at=now(),state=state,no_automatic_retries=True,**identity(),**v))
def prepare():
 assert not (OUT/'protocol.json').exists()
 m=read(ROOT/'final_freeze.json');assert sha(MATRIX)==m['sha256']
 syn=read(OUT/'synthetic_jackknife_result.json');assert not syn['any_failed'] and syn['jobs'][0]['ci_method']=='jackknife'
 files=[WRAPPER]+[LIB/x for x in ['format_function.R','qhet_mvmr.R','phenocov_mvmr.R','strength_mvmr.R','pleiotropy_mvmr.R']]
 protocol={'at':now(),'worker_sha256':sha(__file__),'matrix_sha256':sha(MATRIX),'source_files':{str(f):sha(f) for f in files},'candidate_traits':traits,'cutoffs':[0.25,0.5,1.0],'outcomes':{'EstBB':'GCST90104540','UKBB':'finngen_R7_I9_STR_EXH'},'ci_method':'jackknife','gate':'full significant union LD clumped and harmonised with independent verification; chromosome sensitivity frozen','model':'four-exposure Q minimisation; phenotype covariance from working matrices','interpretation':'exploratory covariance-assumption sensitivity, jackknife conditional on chosen covariance; not proof of independence; report weak conditional F and chromosome sensitivity','nonpositive_matrices':'skip unchanged','multiplicity':'no new confirmatory significance claim','auto_retries':0}
 save('protocol.json',protocol)
 save('protocol_freeze.json',{'at':now(),'protocol_sha256':sha(OUT/'protocol.json'),'worker_sha256':sha(__file__)})
def verify_protocol():
 p=read(OUT/'protocol.json'); f=read(OUT/'protocol_freeze.json')
 assert sha(OUT/'protocol.json')==f['protocol_sha256'] and sha(__file__)==f['worker_sha256']==p['worker_sha256'] and sha(MATRIX)==p['matrix_sha256']
 for path,h in p['source_files'].items():assert sha(path)==h
 return p
def prereq_failed(folder):
 p=folder/'progress.json'
 if p.exists():
  x=read(p);v=str(x.get('status',x.get('state',''))).lower()
  if 'fail' in v or 'error' in v:return v
 p=folder/'status.json'
 if p.exists():
  x=read(p);v=str(x.get('state','')).lower()
  if 'fail' in v or 'error' in v:return v
 return None
def verify_chr():
 f=read(CHR/'freeze.json')
 assert f['state']=='chromosome_sensitivity_complete' and sha(CHR/'summary.json')==f['summary_sha256']
 assert sha(CHR/'protocol.json')==f['protocol_sha256']
 for co in ('EstBB','UKBB'):
  p=CHR/(co+'_freeze.json');x=read(p)
  assert sha(p)==f[co+'_freeze_sha256'] and x['eof_and_full_estimate_agreement']
  assert sha(CHR/(co+'_chromosome_fits.json'))==x['fits_sha256']
  assert sha(CHR/(co+'_chromosome_statistics.json'))==x['stats_sha256']
 return f
def verify_prep(plan):
 a=read(PREP/'independent_prep_audit.json');assert a['all_10_verified'] is True
 assert len(a['rows'])==10
 assert {(r.get('cohort'),r.get('trait')) for r in a['rows']}=={(co,tr) for co in ('EstBB','UKBB') for tr in traits}
 for row in a['rows']:
  assert row.get('rank')==4, 'Four-exposure rank gate failed: '+str(row)
  assert row.get('matched',0)>5, 'Insufficient matched instruments: '+str(row)
 sources=[]
 for co in ('EstBB','UKBB'):
  for target in traits:
   d=PREP/co/target;f=d/'freeze.json';x=read(f);assert x['verification_passed']
   for item in x['files']:
    fp=Path(item['path']);assert fp.exists() and fp.stat().st_size==item['bytes'] and sha(fp)==item['sha256']
   inp=d/(plan['outcomes'][co]+'_harmonised.csv')
   assert inp.exists() and any(Path(z['path'])==inp for z in x['files'])
   sources.append({'cohort':co,'target':target,'input_path':str(inp),'input_sha256':sha(inp),'freeze_sha256':sha(f)})
 return sources
def run():
 plan=verify_protocol()
 with (OUT/'started_once.json').open('x',encoding='utf8') as f:json.dump(dict(at=now(),**identity()),f)
 started=time.monotonic()
 while True:
  errors=[(str(p),prereq_failed(p)) for p in (PREP,CHR)]; errors=[x for x in errors if x[1]]
  if errors:raise RuntimeError('Prerequisite failed without retry: '+str(errors))
  prep=(PREP/'independent_prep_audit.json').exists();chrom=(CHR/'freeze.json').exists()
  status('waiting_for_inputs',prep_verified_file_present=prep,chromosome_freeze_present=chrom,elapsed_seconds=round(time.monotonic()-started,1),completed_slots=0,total_slots=30)
  if prep and chrom:break
  time.sleep(30)
 sources=verify_prep(plan);verify_chr(); assert sha(MATRIX)==plan['matrix_sha256']
 source_lookup={(x['cohort'],x['target']):x for x in sources}
 matrix=read(MATRIX)['matrices'];assert len(matrix)==30
 chromrows={}
 for co in ('EstBB','UKBB'):
  y=read(CHR/(co+'_chromosome_fits.json'))['matrices']
  for target in traits:
   for cut in (.25,.5,1.):
    vals=[z for z in y if z['target']==target and z['threshold']==cut]
    assert len(vals)==22
    chromrows[(co,target,cut)]={'eligible_omissions':sum(z['eligible'] for z in vals),'minimum_omission_eigenvalue':min(z['min_eigenvalue'] for z in vals)}
 save('admission_freeze.json',{'at':now(),'prep_audit_sha256':sha(PREP/'independent_prep_audit.json'),'chr_freeze_sha256':sha(CHR/'freeze.json'),'inputs':sources,'scope':'input admission only; conditional F assessed after model fit'})
 outcomes=[];completed=0
 for m in matrix:
  co,target,cut=m['cohort'],m['target'],m['cut']
  eig=float(np.linalg.eigvalsh(np.array(m['matrix'])).min())
  assert abs(eig-m['min_eigenvalue'])<1e-10
  jid=co+'__'+target+'__'+str(cut).replace('.','_')
  if not m['eligible']:
   outcomes.append({'job_id':jid,'state':'skipped_noneligible_unprojected_covariance','min_eigenvalue':eig,'chromosome_sensitivity':chromrows[(co,target,cut)]});completed+=1
   status('running',completed_slots=completed,total_slots=30,current_job=jid,elapsed_seconds=round(time.monotonic()-started,1))
   continue
  src=source_lookup[(co,target)]
  assert sha(src['input_path'])==src['input_sha256']
  job={'jobs':[{'job_id':jid,'input_csv':linux(src['input_path']),'pcor':m['matrix'],'pcor_traits':m['traits'],'covariance_label':'estimated_null_score_correlation_conditional','ci_method':'jackknife'}]}
  jpath=OUT/(jid+'_job.json');opath=OUT/(jid+'_result.json')
  assert not opath.exists();save(jpath.name,job)
  status('running',completed_slots=completed,total_slots=30,current_job=jid,elapsed_seconds=round(time.monotonic()-started,1))
  proc=subprocess.run(['wsl','--exec','env','OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1','MKL_NUM_THREADS=1','Rscript',linux(WRAPPER),linux(jpath),linux(opath)],capture_output=True,text=True,encoding='utf8',errors='replace')
  (OUT/(jid+'_stdout.log')).write_text(proc.stdout,encoding='utf8');(OUT/(jid+'_stderr.log')).write_text(proc.stderr,encoding='utf8')
  if proc.returncode!=0:raise RuntimeError('MVMR job failed, no retry '+jid+': '+proc.stderr[-1500:])
  o=read(opath);assert not o['any_failed'] and len(o['jobs'])==1
  x=o['jobs'][0];assert x['k']==4 and len(x['result'])==4 and x['ci_method']=='jackknife'
  fs=[float(t['conditional_F']) for t in x['result']]
  assert all(math.isfinite(z) for z in fs)
  item={'job_id':jid,'state':'estimated_exploratory','input_sha256':src['input_sha256'],'result_sha256':sha(opath),'minimum_conditional_F':min(fs),'conditional_F_below_10':min(fs)<10,'chromosome_sensitivity':chromrows[(co,target,cut)],'covariance_uncertainty_propagated':False}
  save(jid+'_freeze.json',dict(at=now(),**item))
  outcomes.append(item);completed+=1
  status('running',completed_slots=completed,total_slots=30,current_job=jid,elapsed_seconds=round(time.monotonic()-started,1),last_job_seconds=x['elapsed_s'])
 save('summary.json',{'at':now(),'scope':'exploratory matched-instrument four-exposure covariance sensitivities','no_confirmatory_multiple_testing_claim':True,'covariance_uncertainty_fully_propagated':False,'slots':outcomes,'estimated':sum(x['state']=='estimated_exploratory' for x in outcomes),'skipped':sum(x['state'].startswith('skipped') for x in outcomes),'weak_F':sum(x.get('conditional_F_below_10',False) for x in outcomes)})
 save('freeze.json',{'at':now(),'protocol_sha256':sha(OUT/'protocol.json'),'admission_sha256':sha(OUT/'admission_freeze.json'),'summary_sha256':sha(OUT/'summary.json'),'state':'complete'})
 status('complete',completed_slots=completed,total_slots=30,elapsed_seconds=round(time.monotonic()-started,1))
if __name__=='__main__':
 try:{'prepare':prepare,'run':run}[sys.argv[1]]()
 except Exception as e:
  status('failed_no_retry',error=str(e),traceback=traceback.format_exc());raise




