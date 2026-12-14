import os,sys,json,hashlib,time,traceback
from pathlib import Path
from datetime import datetime
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
root=Path('H:/卒中血液代谢'); old=root/'阶段AD自动执行_20261016'; analysis=root/'完整GWAS统一LD与MR_20261009'
sys.path[:0]=[str(old/'validated_code'),str(analysis/'code'),str(old/'D/regions/code')]
import pandas as pd,numpy as np
import stage20_cd_evidence as c
import stage17_full_gwas_mr as m
base=root/'StrokeMetis_ApoA1_20261209'/'four_exposure'
traits=['HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct']
outcomes=['GCST90104540','finngen_R7_I9_STR_EXH']
start=time.time()
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()
def write(p,obj):
 t=p.with_name(p.name+'.'+str(os.getpid())+'.tmp');t.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8');os.replace(t,p)
def status(stage,state,n,msg):
 write(base/'progress.json',{'pid':os.getpid(),'stage':stage,'status':state,'updated':datetime.now().astimezone().isoformat(),'completed':n,'total':10,'message':msg,'elapsed_seconds':round(time.time()-start,1),'automatic_retries':0})
def verify_marker(p):
 d=json.loads(p.read_text(encoding='utf-8'));assert d.get('verification_passed') is True,str(p)
 for r in d['files']:
  q=Path(r['path']);assert q.exists() and q.stat().st_size==r['bytes'],str(q)
  if q.stat().st_size<200*1024**2:assert sha(q)==r['sha256'],str(q)
 return d
try:
 status('preflight','running',0,'Verify frozen references and inputs')
 queue=pd.read_csv(analysis/'queue_498.csv')
 records={}
 for cohort in ['EstBB','UKBB']:
  for trait in traits+['ApoA1','ApoB','Total_TG']:
   x=queue[(queue.cohort==cohort)&(queue.trait==trait)];assert len(x)==1,(cohort,trait)
   records[(cohort,trait)]=x.iloc[0].accession
 files=[]
 for acc in sorted(set(records.values())):
  f=analysis/'LD'/f'{acc}_selected.csv';assert f.exists()
  mark=old/'freezes'/f'C_sparse_{acc}.json';verify_marker(mark)
  files.append({'path':str(f),'sha256':sha(f),'sparse_marker':str(mark),'marker_sha256':sha(mark)})
 for o in outcomes:verify_marker(analysis/'freezes'/f'02_index_{o}.json')
 fr=root/'StrokeMetis_ApoA1_20261209'/'final_freeze.json';d=json.loads(fr.read_text(encoding='utf-8'));assert sha(Path(d['path']))==d['sha256']
 write(base/'input_manifest.json',{'at':datetime.now().astimezone().isoformat(),'inputs':files,'reference_ld':'1000G EUR 503, previously frozen','outcome_index_markers':[str(analysis/'freezes'/f'02_index_{o}.json') for o in outcomes],'covariance_marker_sha256':sha(fr),'code_sha256':sha(Path(__file__)),'scope':'instrument preparation only; no MVMR inference; legacy scientific gates; no automatic retries'})
 n=0
 for cohort in ['EstBB','UKBB']:
  for trait in traits:
   status('union_align_clump','running',n,cohort+' '+trait)
   acc=records[(cohort,trait)]
   ids=[records[(cohort,t)] for t in [trait,'ApoB','Total_TG','ApoA1']]
   pool=c.joint_tools(acc,ids[1:]);keys=pool.key.tolist()
   matrix=pool.set_index('key').copy();freq=[]
   for t,aid in zip([trait,'ApoB','Total_TG','ApoA1'],ids):
    z=c.effects(aid,keys)
    matrix=matrix.join(z[['b','s','af']].rename(columns={'b':'bx_'+t,'s':'sx_'+t,'af':'af_'+t}),how='left');freq.append('af_'+t)
   names=[trait,'ApoB','Total_TG','ApoA1']
   cols=['bx_'+t for t in names]+['sx_'+t for t in names]+freq
   ok=np.isfinite(matrix[cols]).all(axis=1)&matrix[['sx_'+t for t in names]].gt(0).all(axis=1)
   ok&=(matrix[freq].max(axis=1)-matrix[freq].min(axis=1)).le(.05)
   pool2=matrix[ok].reset_index().sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).reset_index(drop=True)
   pool2=c.canonical_pool(pool2,trait);selected,maxr=c.joint_clump(pool2)
   folder=base/cohort/trait;folder.mkdir(parents=True,exist_ok=False)
   selected.to_csv(folder/'joint_selected_tools.csv',index=False)
   outcome_records={}
   for o in outcomes:
    aligned=m.fetch_outcome(o,selected)
    aligned.to_csv(folder/(o+'_harmonisation_all.csv'),index=False)
    good=aligned[aligned.status.eq('harmonized')]
    good.to_csv(folder/(o+'_harmonised.csv'),index=False)
    outcome_records[o]={'all':len(aligned),'harmonized':len(good),'statuses':{str(k):int(v) for k,v in aligned.status.value_counts().items()}}
   audit={'cohort':cohort,'trait':trait,'initial_union':len(pool),'four_exposure_aligned':len(pool2),'joint_LD_selected':len(selected),'max_within_10mb_r2':maxr,'outcomes':outcome_records,'inference_admitted':False}
   write(folder/'audit.json',audit)
   listed=[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(folder.iterdir()) if p.is_file()]
   write(folder/'freeze.json',{'verification_passed':True,'scope':'harmonisation only','files':listed,'at':datetime.now().astimezone().isoformat()})
   n+=1;status('union_align_clump','running',n,cohort+' '+trait+' frozen')
 status('union_align_clump','complete',n,'Prepared and froze 10 candidate sets; covariance uncertainty and effect inference remain gated')
except BaseException as e:
 status('error','failed',locals().get('n',0),str(e))
 (base/'ALERT.txt').write_text(traceback.format_exc(),encoding='utf-8')
 raise
