"""C/D conditional worker. No independence certificate can be manufactured from summary data."""
from pathlib import Path
import os,json,sqlite3,hashlib,time,subprocess,shutil
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np,pandas as pd
import stage17_full_gwas_mr as m
from stage4_core import mvivw,conditional_f
from stroke_mr_core import decode_bed
from stage19_ad_controller import CTRL,DATA,ANALYSIS,verify,save,now,freeze,initialize

OUTCOMES=['GCST90104540','finngen_R7_I9_STR_EXH']
CONTROLS={'matched_univariable':[],'ApoB':['ApoB'],'TG':['Total_TG'],'ApoB_TG':['ApoB','Total_TG']}
def canonical(d):
 return d.chromosome.astype('int64').astype(str)+':'+d.base_pair_location.astype('int64').astype(str)+':'+pd.Series([''.join(sorted((e,o))) for e,o in zip(d.effect_allele,d.other_allele)],index=d.index)
def emit(phase,state,**kw):save(CTRL/phase/'status.json',dict(updated_at=now(),state=state,scientific_pass=False,**kw))
def marker_exists(stage):return (CTRL/'freezes'/f'{stage}.json').exists()

def cohort_audit():
 p=CTRL/'C/endpoint_overlap_audit.json'
 if p.exists():return
 save(p,dict(created_at=now(),discovery=dict(exposure='EstBB',outcome='GIG European IS',overlap='known EstBB participation risk; exact overlap not resolved'),
  replication_candidate=dict(exposure='UKBB EUR',outcome='FinnGen R7 I9_STR_EXH',overlap='requires source-level audit; not automatically independent'),
  endpoints=dict(FinnGen_R7='I63/I64 haemorrhage-excluded IS, not certified strict I63-only',MVP='FirstAIS includes AIS/TIA, not identical to discovery IS',FinnGen_R13='embolic stroke secondary; not TOAST CE equivalence'),
  independent_replication_certified=False,required_evidence=['cohort-level overlap documentation','release-specific endpoint equivalence review'],
  reviewer_input_file='C/qualified_external_evidence.json; no missing field defaults to passed'))

def final_screen():
 verify(ANALYSIS/'freezes/05_all_5976_MR_complete.json')
 d=pd.read_csv(ANALYSIS/'tables/full_GWAS_MR_interim.csv');assert len(d)==5976 and d.family_complete.all()
 source=pd.read_csv(ANALYSIS/'queue_498.csv');traits=sorted(source.trait.unique());assert len(traits)==249
 x=d[d.cohort.eq('EstBB')&d.outcome.eq(OUTCOMES[0])].set_index('trait')
 y=d[d.cohort.eq('UKBB')&d.outcome.eq(OUTCOMES[1])].set_index('trait');rows=[]
 for trait in traits:
  a=x.loc[trait];b=y.loc[trait]
  support=bool(a.BH249<.05 and b.BH249<.05 and a.beta*b.beta>0 and a.n_iv>=3 and b.n_iv>=3)
  rows.append(dict(trait=trait,discovery_beta=float(a.beta),discovery_p=float(a.p),discovery_BH249=float(a.BH249),replication_beta=float(b.beta),replication_p=float(b.p),replication_BH249=float(b.BH249),
   discovery_n_iv=int(a.n_iv),replication_n_iv=int(b.n_iv),numerical_support=support,BY_both=bool(a.BY249<.05 and b.BY249<.05),independence_certified=False))
 save(CTRL/'C/final_numerical_screen_all249.json',rows)
 return source,rows

def sparse_effects(a,wanted):
 acc=a['accession'];stage='C_sparse_'+acc
 if marker_exists(stage):verify(CTRL/'freezes'/f'{stage}.json');return
 upstream=verify(DATA/'freezes'/f'03_full_GWAS_{acc}.json')
 raw=next(Path(r['path']) for r in upstream['files'] if r['path'].endswith('.tsv.gz') and 'all_genomewide' not in r['path'])
 expected=json.loads((DATA/'exposure_instruments'/f'{acc}_full_scan_audit.json').read_text(encoding='utf-8'))
 folder=CTRL/'C/sparse';folder.mkdir(exist_ok=True)
 db=folder/f'{acc}.sqlite';temp=folder/f'{acc}.building_{time.time_ns()}.sqlite'
 conn=sqlite3.connect(temp);conn.execute('CREATE TABLE effects (key TEXT,beta REAL,se REAL,eaf REAL,n REAL,neglogp REAL)')
 seen=0;retained=0
 positions={int(k.split(':')[1]) for k in wanted}
 cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','info','n','neg_log_10_p_value']
 for d in pd.read_csv(raw,sep='\t',usecols=cols,chunksize=50000):
  seen+=len(d);d=d[d.base_pair_location.isin(positions)].copy()
  good=d.chromosome.between(1,22)&d.effect_allele.isin(list('ACGT'))&d.other_allele.isin(list('ACGT'))&~(d.effect_allele+d.other_allele).isin(['AT','TA','CG','GC'])
  good&=np.isfinite(d.beta)&np.isfinite(d.standard_error)&d.standard_error.gt(0)&d['info'].ge(.8)&np.minimum(d.effect_allele_frequency,1-d.effect_allele_frequency).ge(.01)
  d=d[good].copy();d['key']=canonical(d);d=d[d.key.isin(wanted)]
  first=d.key.str[-2];sign=np.where(d.effect_allele.eq(first),1,-1)
  z=pd.DataFrame(dict(key=d.key,beta=d.beta*sign,se=d.standard_error,eaf=np.where(sign==1,d.effect_allele_frequency,1-d.effect_allele_frequency),n=d.n,neglogp=d.neg_log_10_p_value))
  conn.executemany('INSERT INTO effects VALUES (?,?,?,?,?,?)',z.itertuples(index=False,name=None));conn.commit();retained+=len(z)
  if seen%10000000==0:emit('C','extracting_full_GWAS_cross_effects',accession=acc,rows_scanned=seen)
 assert seen==expected['expected_variants']
 conn.execute('CREATE INDEX keys ON effects(key)');conn.commit();assert conn.execute('PRAGMA integrity_check').fetchone()[0]=='ok';conn.close()
 if db.exists():db.rename(db.with_suffix('.unfrozen_saved_'+str(time.time_ns())+'.sqlite'))
 os.replace(temp,db)
 audit=folder/f'{acc}_audit.json';save(audit,dict(accession=acc,source=str(raw),source_sha256=expected['sha256'],rows=seen,retained=retained,gzip_CRC_EOF_pass=True,cross_effect_P_filter=False,duplicates_excluded_at_query=True))
 freeze(stage,[db,audit],dict(full_GWAS_cross_effects=True,expected_rows_verified=True,no_P_filter=True))

def effects(acc,keys):
 conn=sqlite3.connect((CTRL/'C/sparse'/f'{acc}.sqlite').resolve().as_uri()+'?mode=ro',uri=True);result=[];keys=sorted(set(keys))
 for i in range(0,len(keys),500):
  z=keys[i:i+500];result.extend(conn.execute('SELECT * FROM effects WHERE key IN ('+','.join('?'*len(z))+')',z).fetchall())
 conn.close();d=pd.DataFrame(result,columns=['key','b','s','af','n','neglogp']);d=d[~d.key.duplicated(keep=False)]
 for col in ['b','s','af','n','neglogp']:d[col]=pd.to_numeric(d[col],errors='coerce').astype(float)
 return d.set_index('key')

def exposure_replication(source):
 rows=[]
 for trait,g in source.groupby('trait'):
  es=g[g.cohort.eq('EstBB')].iloc[0].accession;uk=g[g.cohort.eq('UKBB')].iloc[0].accession
  x=pd.read_csv(ANALYSIS/'LD'/f'{es}_selected.csv');keys=canonical(x).tolist();a=effects(es,keys);b=effects(uk,keys);z=a.join(b,lsuffix='_EST',rsuffix='_UK',how='inner')
  corr=float(z.b_EST.corr(z.b_UK)) if len(z)>=3 else None
  rows.append(dict(trait=trait,EST_selected_tools=len(keys),matched_full_UK_effects=len(z),coverage=len(z)/len(keys) if keys else None,
   sign_concordance=float((z.b_EST*z.b_UK>0).mean()) if len(z) else None,effect_correlation=corr,
   UK_F_min=float(((z.b_UK/z.s_UK)**2).min()) if len(z) else None,UK_significance_not_used_for_selection=True,units_and_overlap_not_automatically_certified=True))
 save(CTRL/'C/exposure_replication_all249.json',rows);assert len(rows)==249
 freeze('C_full_exposure_replication',[CTRL/'C/final_numerical_screen_all249.json',CTRL/'C/exposure_replication_all249.json',CTRL/'C/endpoint_overlap_audit.json'],dict(all249_accounted=True,independence_not_certified=True))
 emit('C','computations_complete_qualification_pending',traits=249,independent_replication_certified=False)

def joint_tools(target,controls):
 parts=[pd.read_csv(ANALYSIS/'LD'/f'{acc}_selected.csv') for acc in [target]+controls]
 pool=pd.concat(parts,ignore_index=True);pool['key']=canonical(pool)
 pool=pool.sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).drop_duplicates('key')
 return pool.reset_index(drop=True)

def joint_clump(pool):
 n=503;stride=(n+3)//4;G={}
 with (m.REF/'EUR.bed').open('rb') as f:
  assert f.read(3)==bytes([108,27,1])
  for index in sorted(pool.bim_index.astype(int).unique()):
   f.seek(3+index*stride);v=decode_bed(f.read(stride),n);assert np.isnan(v).mean()<=.05
   v=np.nan_to_num(v,nan=np.nanmean(v));v-=v.mean();v/=np.linalg.norm(v);G[index]=v
 keep=[]
 for i,r in pool.iterrows():
  previous=[j for j in keep if pool.at[j,'chr37']==r.chr37 and abs(pool.at[j,'pos37']-r.pos37)<=10000000]
  if any(float(np.dot(G[int(r.bim_index)],G[int(pool.at[j,'bim_index'])])**2)>=.001 for j in previous):continue
  keep.append(i)
 maxr=0.
 for k,i in enumerate(keep):
  for j in keep[k+1:]:
   if pool.at[i,'chr37']==pool.at[j,'chr37'] and abs(pool.at[i,'pos37']-pool.at[j,'pos37'])<=10000000:maxr=max(maxr,float(np.dot(G[int(pool.at[i,'bim_index'])],G[int(pool.at[j,'bim_index'])])**2))
 assert maxr<.001
 return pool.loc[keep].copy(),maxr

def canonical_pool(pool,target):
 pool=pool.copy();comp=str.maketrans('ACGT','TGCA')
 pool['effect_allele']=pool.key.str[-2];pool['other_allele']=pool.key.str[-1]
 pool['effect_allele_frequency']=pool['af_'+target]
 pool['ea37']=[e.translate(comp) if s=='-' else e for e,s in zip(pool.effect_allele,pool.strand38to37)]
 pool['oa37']=[e.translate(comp) if s=='-' else e for e,s in zip(pool.other_allele,pool.strand38to37)]
 return pool

def lipid_case(a,source):
 acc=a['accession'];stage='D_lipid_'+acc
 if marker_exists(stage):verify(CTRL/'freezes'/f'{stage}.json');return
 cohort=source[source.cohort.eq(a['cohort'])];controls={t:cohort[cohort.trait.eq(t)].iloc[0].accession for t in ['ApoB','Total_TG']}
 pool=joint_tools(acc,list(dict.fromkeys(controls.values())));keys=pool.key.tolist();all_traits=list(dict.fromkeys([a['trait'],'ApoB','Total_TG']))
 matrix=pool.set_index('key').copy();freq=[]
 for trait in all_traits:
  source_acc=acc if trait==a['trait'] else controls[trait];z=effects(source_acc,keys)
  matrix=matrix.join(z[['b','s','af']].rename(columns={'b':'bx_'+trait,'s':'sx_'+trait,'af':'af_'+trait}),how='left');freq.append('af_'+trait)
 cols=['bx_'+t for t in all_traits]+['sx_'+t for t in all_traits]
 ok=np.isfinite(matrix[cols]).all(axis=1)&matrix[['sx_'+t for t in all_traits]].gt(0).all(axis=1)
 ok&=(matrix[freq].max(axis=1)-matrix[freq].min(axis=1)).le(.05)
 pool=matrix[ok].reset_index().sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).reset_index(drop=True)
 pool=canonical_pool(pool,a['trait'])
 z,maxr=joint_clump(pool);folder=CTRL/'D/lipid'/acc;folder.mkdir(parents=True,exist_ok=True)
 z.to_csv(folder/'joint_selected_tools.csv',index=False);rows=[];expected=[]
 for outcome in OUTCOMES:
  aligned=m.fetch_outcome(outcome,z);aligned=aligned[aligned.status.eq('harmonized')].copy()
  for excluded in ['none','APOE','whole_chr19']:
   keep=np.ones(len(aligned),bool)
   if excluded=='APOE':keep=~(aligned.chromosome.eq(19)&aligned.base_pair_location.between(43908684,45908684)).to_numpy()
   elif excluded=='whole_chr19':keep=aligned.chromosome.ne(19).to_numpy()
   g=aligned[keep]
   for name,ctrl in CONTROLS.items():
    traits=list(dict.fromkeys([a['trait']]+ctrl));X=g[['bx_'+t for t in traits]].to_numpy();S=g[['sx_'+t for t in traits]].to_numpy()
    tag=name+'__'+outcome+'__'+excluded
    base=dict(id=tag,accession=acc,trait=a['trait'],cohort=a['cohort'],outcome=outcome,model=name,excluded=excluded,n_iv=len(g),independence_certified=False)
    if len(g)<=len(traits) or np.linalg.matrix_rank(X)<len(traits):rows.append(dict(**base,status='unidentifiable',beta=None,se=None,p=None));continue
    fit=mvivw(X,g.by.to_numpy(),g.sy.to_numpy());F0=conditional_f(X,S);f_sensitivity=[conditional_f(X,S,rho=r) for r in [0,.3,.6,.9]]
    b,se,p=fit['beta'][0],fit['se'][0],fit['p'][0]
    rows.append(dict(**base,status='estimated_under_unknown_covariance',beta=float(b),se=float(se),p=float(p),OR=float(np.exp(np.clip(b,-700,700))),
     CI_lower=float(np.exp(np.clip(b-1.96*se,-700,700))),CI_upper=float(np.exp(np.clip(b+1.96*se,-700,700))),condition_number=fit['condition_number'],F_target_sensitivity_min=float(min(f[0] for f in f_sensitivity)),
     all_traits_F_min=float(min(min(f) for f in f_sensitivity)),true_covariance_known=False))
    inp=pd.DataFrame(X,columns=['bx_'+t for t in traits]);
    for j,t in enumerate(traits):inp['sx_'+t]=S[:,j]
    inp['by']=g.by.to_numpy();inp['sy']=g.sy.to_numpy();inp.to_csv(folder/(tag+'.csv'),index=False)
    for j,t in enumerate(traits):expected.append(dict(id=tag,term=t,beta=float(fit['beta'][j]),se=float(fit['se'][j]),F0=float(F0[j])))
 assert len(rows)==24
 save(folder/'estimates.json',rows);pd.DataFrame(expected,columns=['id','term','beta','se','F0']).to_csv(folder/'expected.csv',index=False)
 if expected:
  r=subprocess.run(['wsl.exe','-d','Ubuntu-22.04','--','env','OPENBLAS_NUM_THREADS=1','Rscript','/mnt/h/卒中血液代谢/'+CTRL.name+'/validated_code/stage20_mvmr_check.R','/mnt/h/卒中血液代谢/'+CTRL.name+'/D/lipid/'+acc],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=900)
  save(folder/'R_run.json',dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr));assert r.returncode==0,r.stderr
 freeze(stage,list(folder.iterdir()),dict(planned_target_estimates=24,joint_LD_r2_max=maxr,independent_R_checks=bool(expected),not_independent_causal_certification=True))

def regional_orders(source,screen):
 selected={r['trait'] for r in screen if r['numerical_support']}|{'L_VLDL_FC_pct','S_VLDL_CE_pct'};orders=[]
 for a in source[source.trait.isin(selected)].to_dict('records'):
  d=pd.read_csv(ANALYSIS/'LD'/f"{a['accession']}_selected.csv").sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).head(3)
  for r in d.itertuples():
   orders.append(dict(accession=a['accession'],trait=a['trait'],cohort=a['cohort'],chrom=int(r.chromosome),center38=int(r.base_pair_location),anchor_key=r.key,
    outcomes=OUTCOMES,windows_bp=[250000,500000,1000000],p12=[1e-6,1e-5,1e-4],L=[10,20],ridge=[.02,.1],
    gate='full regional variants; reference and allele diagnostics; heuristic RSS gate; original qualified leads retained; no capacity-saturated target certification',
    status='queued_for_regional_handler',prior_candidate=a['trait'] in ['L_VLDL_FC_pct','S_VLDL_CE_pct']))
 old=json.loads((m.E/'卒中机制深化_20260921/audit/regions.json').read_text(encoding='utf-8'))
 save(CTRL/'D/regional_work_orders.json',dict(created_at=now(),orders=orders,old_four_regions_must_be_retained=old,
  full_region_handler='work/stage21_multisignal_regions.py',execution_state='awaiting_verified_handler',computations_complete=False))
 # Persistent Codex goal owns implementation and verification of this queued handler.
 # Never treat work-order generation as completed colocalisation.

def run():
 initialize();cohort_audit();lock=CTRL/'CD.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
 with os.fdopen(fd,'w') as f:json.dump(dict(pid=os.getpid(),at=now()),f)
 try:
  # The first execution completes C and lipid-adjusted D. The supervisor's
  # next bounded CD retry enters the frozen regional handler from its checkpoint.
  if marker_exists('D_lipid_and_remaining_regional_tasks'):
   import stage21_multisignal_regions as regional
   regional.run()
   return
  while not (ANALYSIS/'freezes/05_all_5976_MR_complete.json').exists():
   emit('C','waiting_for_complete_B_family',MR_frozen=len(list((ANALYSIS/'freezes').glob('04_MR_*.json'))),planned=5976)
   emit('D','waiting_for_complete_C_inputs');time.sleep(30)
  source,screen=final_screen();wanted=set()
  for a in source.to_dict('records'):
   d=pd.read_csv(ANALYSIS/'LD'/f"{a['accession']}_selected.csv");wanted.update(canonical(d))
  for a in source.to_dict('records'):sparse_effects(a,wanted)
  exposure_replication(source)
  for a in source.to_dict('records'):
   emit('D','systematic_lipid_adjustment',accession=a['accession']);lipid_case(a,source)
  rows=[]
  for p in (CTRL/'D/lipid').glob('*/estimates.json'):rows.extend(json.loads(p.read_text(encoding='utf-8')))
  assert len(rows)==11952
  pvalues=np.array([r['p'] if r.get('p') is not None else 1 for r in rows]);order=np.argsort(pvalues);adj=np.empty(len(rows));adj[order]=np.minimum(1,np.maximum.accumulate(pvalues[order]*(len(rows)-np.arange(len(rows)))))
  for r,p in zip(rows,adj):r['Holm11952']=float(p)
  save(CTRL/'D/lipid_all11952.json',rows);regional_orders(source,screen)
  emit('D','lipid_computation_complete_regional_validation_pending',target_estimates=11952,regional_work_orders_created=True,true_covariance_known=False)
  freeze('D_lipid_and_remaining_regional_tasks',[CTRL/'D/lipid_all11952.json',CTRL/'D/regional_work_orders.json'],dict(lipid_only_complete=True,regional_calculation_not_complete=True))
  import stage21_multisignal_regions as regional
  regional.run()
 finally:lock.unlink()

if __name__=='__main__':run()
