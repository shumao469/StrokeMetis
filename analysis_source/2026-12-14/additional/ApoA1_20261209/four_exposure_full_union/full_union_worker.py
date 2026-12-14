import os,sys,json,hashlib,time,sqlite3,traceback
from pathlib import Path
from datetime import datetime
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
root=Path('H:/卒中血液代谢'); old=root/'阶段AD自动执行_20261016'; analysis=root/'完整GWAS统一LD与MR_20261009'; raw=root/'全代谢GWAS系统筛选_20261008'
sys.path[:0]=[str(old/'validated_code'),str(analysis/'code'),str(old/'D/regions/code')]
import pandas as pd,numpy as np
import stage20_cd_evidence as c
import stage17_full_gwas_mr as m
base=root/'StrokeMetis_ApoA1_20261209'/'four_exposure_full_union';base.mkdir(exist_ok=True)
traits=['HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct']
controls=['ApoB','Total_TG','ApoA1'];outcomes=['GCST90104540','finngen_R7_I9_STR_EXH']
start=time.time()
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def save(p,obj):
 tmp=p.with_name(p.name+'.'+str(os.getpid())+'.tmp');tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf8');os.replace(tmp,p)
def status(stage,n,total,msg,**kwargs):
 save(base/'progress.json',dict(pid=os.getpid(),stage=stage,status='running',updated=datetime.now().astimezone().isoformat(),completed=n,total=total,message=msg,elapsed_seconds=round(time.time()-start,1),automatic_retries=0,**kwargs))
def verify_marker(path, hash_limit=200*1024**2):
 d=json.loads(path.read_text(encoding='utf8'));assert d.get('verification_passed') is True,path
 for r in d['files']:
  p=Path(r['path']);assert p.exists() and p.stat().st_size==r['bytes'],p
  if p.stat().st_size<hash_limit:assert sha(p)==r['sha256'],p
 return d
def freeze(folder,paths,extra):
 rows=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in paths]
 save(folder/'freeze.json',dict(verification_passed=True,created_at=datetime.now().astimezone().isoformat(),files=rows,**extra))
def query(db,keys):
 conn=sqlite3.connect(db.resolve().as_uri()+'?mode=ro',uri=True);out=[];keys=sorted(set(keys))
 for i in range(0,len(keys),500):
  sub=keys[i:i+500];out.extend(conn.execute('SELECT * FROM effects WHERE key IN ('+','.join('?'*len(sub))+')',sub).fetchall())
 conn.close();d=pd.DataFrame(out,columns=['key','b','s','af','n','neglogp']);d=d[~d.key.duplicated(keep=False)]
 for col in ['b','s','af','n','neglogp']:d[col]=pd.to_numeric(d[col],errors='coerce').astype(float)
 return d.set_index('key')
try:
 status('preflight',0,16,'Verify frozen sources and construct full union')
 q=pd.read_csv(analysis/'queue_498.csv');records={};pools={};wanted={};man=[]
 for co in ['EstBB','UKBB']:
  for trait in traits+controls:
   z=q[(q.cohort==co)&(q.trait==trait)];assert len(z)==1
   records[(co,trait)]=z.iloc[0].to_dict()
  per={}
  for trait in traits+controls:
   acc=records[(co,trait)]['accession'];p=analysis/'LD'/f'{acc}_all_LD_status.csv'
   marker=analysis/'freezes'/f'03_LD_{acc}.json'
   if not marker.exists():
    matches=list((analysis/'freezes').glob('*'+acc+'*.json'))
    raise RuntimeError('LD marker missing '+str(marker)+' alternatives '+str(matches[:4]))
   verify_marker(marker);d=pd.read_csv(p,low_memory=False)
   d=d[d.status.isin(['selected','LD_pruned'])].copy();assert len(d) and d.key.is_unique
   assert d.bim_index.notna().all() and d.chr37.notna().all()
   per[trait]=d
   man.append({'cohort':co,'trait':trait,'accession':acc,'ld_file':str(p),'sha256':sha(p),'marker':str(marker),'marker_sha256':sha(marker)})
  for trait in traits:
   d=pd.concat([per[v] for v in [trait]+controls],ignore_index=True)
   d=d.sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).drop_duplicates('key')
   pools[(co,trait)]=d.reset_index(drop=True)
  wanted[co]=set().union(*(set(pools[(co,t)].key) for t in traits))
 for o in outcomes:verify_marker(analysis/'freezes'/f'02_index_{o}.json')
 save(base/'input_manifest.json',{'code_sha256':sha(Path(__file__)),'files':man,'union_keys':{k:len(v) for k,v in wanted.items()},'automatic_retries':0,'LD':'1000 Genomes EUR dosage r2<0.001,10Mb; full GWS union before joint clump'})
 (base/'sparse').mkdir(exist_ok=True)
 done=0
 for co in ['EstBB','UKBB']:
  keys=wanted[co];positions={int(k.split(':')[1]) for k in keys}
  for trait in traits+controls:
   rec=records[(co,trait)];acc=rec['accession'];marker=raw/'freezes'/f'03_full_GWAS_{acc}.json';up=verify_marker(marker)
   source=next(Path(r['path']) for r in up['files'] if r['path'].endswith('.tsv.gz') and 'all_genomewide' not in r['path'])
   expected=int(rec['expected_variants']);db=base/'sparse'/f'{acc}.sqlite';assert not db.exists()
   conn=sqlite3.connect(db);conn.execute('CREATE TABLE effects (key TEXT,b REAL,s REAL,af REAL,n REAL,neglogp REAL)')
   seen=ret=0
   cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','info','n','neg_log_10_p_value']
   status('full_gwas_cross_effect_scan',done,16,co+' '+trait,rows_scanned=0,expected_rows=expected)
   for d in pd.read_csv(source,sep='\t',usecols=cols,chunksize=100000):
    seen+=len(d);d=d[d.base_pair_location.isin(positions)].copy()
    good=d.chromosome.between(1,22)&d.effect_allele.isin(list('ACGT'))&d.other_allele.isin(list('ACGT'))&~(d.effect_allele+d.other_allele).isin(['AT','TA','CG','GC'])
    good &= np.isfinite(d.beta)&np.isfinite(d.standard_error)&d.standard_error.gt(0)&d['info'].ge(.8)&np.minimum(d.effect_allele_frequency,1-d.effect_allele_frequency).ge(.01)
    d=d[good].copy();d['key']=c.canonical(d);d=d[d.key.isin(keys)]
    sign=np.where(d.effect_allele.eq(d.key.str[-2]),1,-1)
    z=pd.DataFrame(dict(key=d.key,b=d.beta*sign,s=d.standard_error,af=np.where(sign==1,d.effect_allele_frequency,1-d.effect_allele_frequency),n=d.n,neglogp=d.neg_log_10_p_value))
    conn.executemany('INSERT INTO effects VALUES (?,?,?,?,?,?)',z.itertuples(index=False,name=None));ret+=len(z)
    if seen%5000000==0:conn.commit();status('full_gwas_cross_effect_scan',done,16,co+' '+trait,rows_scanned=seen,expected_rows=expected)
   assert seen==expected,(acc,seen,expected)
   conn.execute('CREATE INDEX keys ON effects(key)');conn.commit();assert conn.execute('PRAGMA integrity_check').fetchone()[0]=='ok';conn.close()
   audit=base/'sparse'/f'{acc}_audit.json';save(audit,{'accession':acc,'source':str(source),'source_marker':str(marker),'rows':seen,'retained':ret,'gzip_CRC_EOF_pass':True,'cross_effect_P_filter':False,'duplicates_excluded_at_query':True})
   save(base/'sparse'/f'{acc}_freeze.json',{'verification_passed':True,'files':[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size} for p in [db,audit]]})
   done+=1;status('full_gwas_cross_effect_scan',done,16,co+' '+trait+' frozen',rows_scanned=seen,expected_rows=expected)
 n=0
 for co in ['EstBB','UKBB']:
  for trait in traits:
   status('union_align_clump',n,10,co+' '+trait)
   pool=pools[(co,trait)];keys=pool.key.tolist();names=[trait]+controls
   matrix=pool.set_index('key').copy();freq=[]
   for t in names:
    aid=records[(co,t)]['accession'];z=query(base/'sparse'/f'{aid}.sqlite',keys)
    matrix=matrix.join(z[['b','s','af']].rename(columns={'b':'bx_'+t,'s':'sx_'+t,'af':'af_'+t}),how='left');freq.append('af_'+t)
   cols=['bx_'+t for t in names]+['sx_'+t for t in names]+freq
   ok=np.isfinite(matrix[cols]).all(axis=1)&matrix[['sx_'+t for t in names]].gt(0).all(axis=1)
   ok&=(matrix[freq].max(axis=1)-matrix[freq].min(axis=1)).le(.05)
   d=matrix[ok].reset_index().sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).reset_index(drop=True)
   d=c.canonical_pool(d,trait);selected,maxr=c.joint_clump(d)
   folder=base/co/trait;folder.mkdir(parents=True,exist_ok=False)
   selected.to_csv(folder/'joint_selected_tools.csv',index=False);counts={}
   for o in outcomes:
    z=m.fetch_outcome(o,selected);z.to_csv(folder/(o+'_harmonisation_all.csv'),index=False)
    good=z[z.status.eq('harmonized')];good.to_csv(folder/(o+'_harmonised.csv'),index=False)
    counts[o]={'all':len(z),'harmonized':len(good),'statuses':{str(k):int(v) for k,v in z.status.value_counts().items()}}
   audit={'cohort':co,'trait':trait,'initial_union':len(pool),'four_exposure_aligned':len(d),'joint_LD_selected':len(selected),'max_within_10mb_r2':maxr,'outcomes':counts,'inference_admitted':False}
   save(folder/'audit.json',audit);freeze(folder,list(folder.iterdir()),{'scope':'full significant union; harmonisation only'})
   n+=1;status('union_align_clump',n,10,co+' '+trait+' frozen')
 rows=[]
 for co in ['EstBB','UKBB']:
  for t in traits:
   p=base/co/t;f=json.loads((p/'freeze.json').read_text(encoding='utf8'))
   for r in f['files']:
    x=Path(r['path']);assert x.stat().st_size==r['bytes'] and sha(x)==r['sha256']
   a=json.loads((p/'audit.json').read_text(encoding='utf8'));o=outcomes[0] if co=='EstBB' else outcomes[1]
   d=pd.read_csv(p/(o+'_harmonised.csv'));names=[t]+controls
   assert d.key.is_unique and d.status.eq('harmonized').all() and len(d)==a['outcomes'][o]['harmonized']
   x=d[['bx_'+v for v in names]].to_numpy();assert np.isfinite(x).all() and a['max_within_10mb_r2']<.001
   rows.append(dict(cohort=co,trait=t,union=a['initial_union'],four_exposure=a['four_exposure_aligned'],ld=a['joint_LD_selected'],matched=len(d),rank=int(np.linalg.matrix_rank(x))))
 save(base/'independent_prep_audit.json',{'at':datetime.now().astimezone().isoformat(),'all_10_verified':len(rows)==10,'scope':'disk hash and shape; no inference certification','rows':rows})
 save(base/'progress.json',{'pid':os.getpid(),'stage':'complete','status':'complete','updated':datetime.now().astimezone().isoformat(),'completed':10,'total':10,'message':'All full-union prepared sets and disk hashes verified','elapsed_seconds':round(time.time()-start,1),'automatic_retries':0})
except BaseException as e:
 save(base/'progress.json',{'pid':os.getpid(),'stage':'error','status':'failed','updated':datetime.now().astimezone().isoformat(),'message':str(e),'automatic_retries':0})
 (base/'ALERT.txt').write_text(traceback.format_exc(),encoding='utf8');raise
