"""A-D supervisor: exact project-owned jobs only, bounded recovery, no scientific gate relaxation."""
from pathlib import Path
import argparse,ctypes,datetime,hashlib,json,os,shutil,socket,subprocess,sys,threading,time
import requests
import stage7_pipeline as gate

WORK=Path(__file__).resolve().parent
ROOT=Path('H:/卒中血液代谢');CTRL=ROOT/'阶段AD自动执行_20261016'
DATA=ROOT/'全代谢GWAS系统筛选_20261008';ANALYSIS=ROOT/'完整GWAS统一LD与MR_20261009'
POLICY=WORK/'stage19_AD_goals.json';PLAN=WORK/'阶段AD自动执行目标.md'

def save(path,value):
 # Windows scanners/readers can briefly deny replacement of an existing JSON
 # marker. Keep the same atomic-write semantics, but use a process-unique temp
 # name and bounded retries; this changes persistence only, not analysis data.
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 temp=path.with_name(path.name+f'.{os.getpid()}.{threading.get_ident()}.{time.time_ns()}.writing')
 try:
  with temp.open('x',encoding='utf-8',newline='') as f:
   json.dump(value,f,ensure_ascii=False,indent=2);f.flush();os.fsync(f.fileno())
  for attempt in range(6):
   try:
    os.replace(temp,path);return
   except PermissionError:
    if attempt==5:raise
    time.sleep(min(.1*(2**attempt),1.0))
 finally:
  if temp.exists():temp.unlink()
def now():return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
def verify(marker,large=True):
 a=json.loads(Path(marker).read_text(encoding='utf-8'));assert a['verification_passed']
 for r in a['files']:
  p=Path(r['path']);assert p.exists() and p.stat().st_size==r['bytes'],str(p)
  if large or p.stat().st_size<100*1024**2:assert gate.sha(p)==r['sha256'],str(p)
 return a
def freeze(stage,files,details):
 previous=gate.OUT;gate.OUT=CTRL
 try:
  if gate.frozen(stage):return
  gate.freeze(stage,files,dict(passed=True,**details))
 finally:gate.OUT=previous

def active(pid):
 # A still-active PID is treated as occupied, not automatically killed or reused.
 h=ctypes.windll.kernel32.OpenProcess(0x1000,False,int(pid))
 if not h:return False
 try:
  code=ctypes.c_ulong();return bool(ctypes.windll.kernel32.GetExitCodeProcess(h,ctypes.byref(code))) and code.value==259
 finally:ctypes.windll.kernel32.CloseHandle(h)

def archive_stale(path):
 path=Path(path)
 if not path.exists():return
 record=json.loads(path.read_text(encoding='utf-8'));pid=record['pid']
 if active(pid):
  script="Get-CimInstance Win32_Process -Filter 'ProcessId="+str(int(pid))+"' | Select-Object Name,CommandLine | ConvertTo-Json -Compress"
  r=subprocess.run(['powershell.exe','-NoProfile','-Command',script],capture_output=True,text=True,encoding='utf-8',timeout=30)
  assert r.returncode==0
  info=json.loads(r.stdout) if r.stdout.strip() else {}
  if info.get('Name')=='python.exe' and any(n in (info.get('CommandLine') or '') for n in ['stage16_resume_downloads.py','stage18_resource_guard.py','stage19_ad_controller.py','stage20_cd_evidence.py']):
   raise RuntimeError('Live project worker owns lock: '+str(path))
 # Only exact, known task-owned lock files are renamed; no raw data is deleted.
 allowed={DATA/'RUNNING.lock',ANALYSIS/'analysis.lock',ANALYSIS/'indices.lock',ANALYSIS/'compute_slot.lock',CTRL/'supervisor.lock',CTRL/'CD.lock'}
 assert path.resolve() in {p.resolve() for p in allowed}
 path.rename(path.with_name(path.name+'.stale_'+str(time.time_ns())+'.json'))

def initialize():
 for d in ['', 'freezes','logs','code','status','C','D']:(CTRL/d).mkdir(parents=True,exist_ok=True)
 if (CTRL/'freezes/00_goals_and_execution_policy.json').exists():
  verify(CTRL/'freezes/00_goals_and_execution_policy.json');return
 goals=json.loads(POLICY.read_text(encoding='utf-8'));assert goals['planned_sources']==498 and goals['planned_MR_tests']==5976
 for source in [PLAN,POLICY,WORK/'stage19_ad_controller.py',WORK/'stage20_cd_evidence.py',WORK/'stage20_mvmr_check.R']:
  shutil.copy2(source,CTRL/'code'/source.name)
 shutil.copy2(PLAN,CTRL/'阶段AD自动执行目标.md');shutil.copy2(POLICY,CTRL/'goals.json')
 probe=CTRL/'write_read_probe.bin';payload=bytes(range(256))*4096
 if probe.exists():assert probe.read_bytes()==payload
 else:probe.write_bytes(payload)
 assert gate.sha(probe)==hashlib.sha256(payload).hexdigest()
 save(CTRL/'baseline.json',dict(created_at=now(),source_frozen=len(list((DATA/'freezes').glob('03_full_GWAS_*.json'))),
  LD_frozen=len(list((ANALYSIS/'freezes').glob('03_LD_*.json'))),MR_frozen=len(list((ANALYSIS/'freezes').glob('04_MR_*.json'))),
  no_figures_or_web_changes=True,no_windows_startup_or_scheduled_task=True))
 freeze('00_goals_and_execution_policy',[CTRL/'goals.json',CTRL/'阶段AD自动执行目标.md',CTRL/'baseline.json',probe,*list((CTRL/'code').iterdir())],dict(goals=['A','B','C','D'],scientific_completion_distinguished_from_execution=True))

TLS=threading.local()
def network_preflight():
 import pandas as pd
 queue=pd.read_csv(DATA/'queue_498.csv');last=json.loads((DATA/'pipeline_status.json').read_text(encoding='utf-8'))
 acc=last.get('accession');z=queue[queue.accession.eq(acc)];a=(z if len(z) else queue).iloc[0]
 tests=[]
 for mode in ['environment','direct_public_HTTPS']:
  session=requests.Session();session.trust_env=(mode=='environment')
  try:
   with session.get(a.url,headers={'Range':'bytes=0-0','Accept-Encoding':'identity'},stream=True,timeout=(15,25)) as r:
    r.raise_for_status();assert r.status_code==206 and r.headers['Content-Range']==f'bytes 0-0/{int(a.bytes)}'
    assert len(r.raw.read(1))==1
   tests.append(dict(mode=mode,passed=True));save(CTRL/'status/network_preflight.json',dict(at=now(),selected_mode=mode,tests=tests,TLS_verification_enabled=True,credentials_not_stored=True));return mode
  except Exception as e:tests.append(dict(mode=mode,passed=False,error_type=type(e).__name__))
  finally:session.close()
 save(CTRL/'status/network_preflight.json',dict(at=now(),selected_mode=None,tests=tests,TLS_verification_enabled=True))
 raise RuntimeError('No verified official HTTPS route available; keep partials and wait for network')

def source_worker():
 import stage16_resume_downloads as old
 import stage12_systematic_gwas as scan
 initialize();mode=network_preflight();gate.OUT=DATA
 def request(url,**kw):
  if not hasattr(TLS,'session'):
   TLS.session=requests.Session();TLS.session.trust_env=(mode=='environment')
  r=TLS.session.get(url,timeout=(60,90),**kw);r.raise_for_status();return r
 old.request=request
 original=scan.process
 def process(a):
  for attempt in range(3):
   try:return original(a)
   except PermissionError:
    if attempt==2:raise
    time.sleep(5*(attempt+1))
 scan.process=process
 old.run()

def status():
 nA=len(list((DATA/'freezes').glob('03_full_GWAS_*.json')));nLD=len(list((ANALYSIS/'freezes').glob('03_LD_*.json')));nB=len(list((ANALYSIS/'freezes').glob('04_MR_*.json')))
 result=dict(updated_at=now(),A=dict(completed=nA,planned=498,complete=nA==498),B=dict(LD=nLD,MR=nB,planned_MR=5976,complete=nLD==498 and nB==5976))
 for phase in ['C','D']:
  p=CTRL/phase/'status.json';result[phase]=json.loads(p.read_text(encoding='utf-8')) if p.exists() else dict(state='waiting_for_inputs',scientific_pass=False)
 save(CTRL/'status/stages.json',result);return result

def supervise():
 initialize()
 verify(CTRL/'freezes/01_execution_preflight.json')
 for name in ['stage19_ad_controller.py','stage20_cd_evidence.py','stage20_mvmr_check.R']:
  assert gate.sha(WORK/name)==gate.sha(CTRL/'validated_code'/name),'Live execution code changed after preflight'
 for p in [CTRL/'supervisor.lock',DATA/'RUNNING.lock',ANALYSIS/'analysis.lock',ANALYSIS/'indices.lock',ANALYSIS/'compute_slot.lock',CTRL/'CD.lock']:archive_stale(p)
 fd=os.open(CTRL/'supervisor.lock',os.O_CREAT|os.O_EXCL|os.O_WRONLY)
 with os.fdopen(fd,'w') as f:json.dump(dict(pid=os.getpid(),created_at=now()),f)
 jobs={};attempts={};next_retry={};blocked={}
 specs={'A':[str(WORK/'stage19_ad_controller.py'),'source'], 'B':[str(WORK/'stage18_resource_guard.py'),'analysis'], 'CD':[str(WORK/'stage20_cd_evidence.py')]}
 try:
  while True:
   state=status()
   for name,args in specs.items():
    p=jobs.get(name)
    if p is not None and p.poll() is None:continue
    if p is not None:
     code=p.returncode;save(CTRL/'status'/f'{name}_last_exit.json',dict(time=now(),returncode=code))
     jobs.pop(name)
     if code!=0:
      log=CTRL/'logs'/f'{name}_{attempts[name]}.stderr.log';message=log.read_text(encoding='utf-8',errors='replace') if log.exists() else ''
      if any(s in message for s in ['AssertionError','Frozen artifact changed','Rank deficient','No verified official HTTPS route','Insufficient matched']):blocked[name]='validation_or_required_input_failure';continue
     next_retry[name]=time.time()+300
    complete=state['A']['complete'] if name=='A' else state['B']['complete'] if name=='B' else (CTRL/'freezes/CD_compute_and_boundary_report.json').exists()
    if complete or name in blocked or time.time()<next_retry.get(name,0):continue
    if attempts.get(name,0)>=3:blocked[name]='three_worker_attempts_exhausted_requires_review';continue
    lock_paths=[DATA/'RUNNING.lock'] if name=='A' else [ANALYSIS/'analysis.lock',ANALYSIS/'compute_slot.lock'] if name=='B' else [CTRL/'CD.lock']
    for lock in lock_paths:
     if lock.exists():archive_stale(lock)
    attempts[name]=attempts.get(name,0)+1
    stdout=(CTRL/'logs'/f'{name}_{attempts[name]}.stdout.log').open('ab');stderr=(CTRL/'logs'/f'{name}_{attempts[name]}.stderr.log').open('ab')
    try:jobs[name]=subprocess.Popen([sys.executable,'-X','utf8',*args],cwd=WORK.parent,stdout=stdout,stderr=stderr,creationflags=subprocess.CREATE_NO_WINDOW)
    finally:stdout.close();stderr.close()
    save(CTRL/'status'/f'{name}_process.json',dict(pid=jobs[name].pid,args=args,attempt=attempts[name],started_at=now()))
   save(CTRL/'status/supervisor.json',dict(updated_at=now(),pid=os.getpid(),active_jobs={n:p.pid for n,p in jobs.items() if p.poll() is None},blocked=blocked,retry_policy='max3 process attempts; 5min backoff; no automatic statistical gate changes',OS_restart_recovery_configured=False))
   if state['A']['complete'] and state['B']['complete'] and (CTRL/'freezes/CD_compute_and_boundary_report.json').exists():return
   if blocked and not any(p.poll() is None for p in jobs.values()):return
   time.sleep(30)
 finally:(CTRL/'supervisor.lock').unlink()

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['initialize','source','supervise']);args=p.parse_args()
 if args.mode=='initialize':initialize()
 elif args.mode=='source':source_worker()
 else:supervise()
