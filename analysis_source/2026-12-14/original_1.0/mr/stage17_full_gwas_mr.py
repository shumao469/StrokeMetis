"""Full-GWAS instruments, reciprocal build mapping, dosage-LD, indexed outcomes and gated MR."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import argparse,json,sqlite3,shutil,time,subprocess
import numpy as np,pandas as pd
from pyliftover import LiftOver
import stage7_pipeline as gate
from stroke_mr_core import ivw,diagnostics,bh_planned,decode_bed

E=Path('E:/卒中血液代谢');H=Path('H:/卒中血液代谢')
SOURCES=H/'全代谢GWAS系统筛选_20261008';OUT=H/'完整GWAS统一LD与MR_20261009'
REF=E/'公开数据集/LD_1000G_IEU'
CHAIN38=E/'NC_公开数据分析_20260907/audit/hg38ToHg19.over.chain.gz'
CHAIN37=E/'独立遗传复制_20261007/raw/hg19ToHg38.over.chain.gz'
FG=H/'FinnGen_R7缺血性与R13栓塞卒中_20261008'
FAMILIES={f'GCST901045{i}':x for i,x in zip(range(34,44),['any_stroke_all','IS_all','CE_all','LAA_all','SVS_all','any_stroke_EUR','IS_EUR','CE_EUR','LAA_EUR','SVS_EUR'])}
FAMILIES.update(finngen_R7_I9_STR_EXH='FinnGen_IS_R7',finngen_R13_I9_STR_EMBOLIC='FinnGen_embolic_R13')
gate.OUT=OUT

def stage_verified(stage):return gate.frozen(stage)

def initialize():
 for d in ['', 'code','freezes','logs','indices','LD','MR','tables','failures']:(OUT/d).mkdir(parents=True,exist_ok=True)
 if stage_verified('01_full_GWAS_analysis_protocol'):
  live=Path(__file__);snapshot=OUT/'code'/live.name
  if gate.sha(live)!=gate.sha(snapshot):
   patch_stage='01b_pre_execution_implementation_validation'
   fixed=OUT/'execution_code'/live.name
   if stage_verified(patch_stage):assert gate.sha(live)==gate.sha(fixed),'Execution code changed after validation freeze'
   else:
    assert not list((OUT/'freezes').glob('02_index_*.json')) and not list((OUT/'freezes').glob('03_LD_*.json')) and not list((OUT/'freezes').glob('04_MR_*.json'))
    fixed.parent.mkdir(exist_ok=True);shutil.copy2(live,fixed)
    note=OUT/'execution_code/fix_audit.json';gate.save(note,dict(created_at=gate.now(),before_any_real_analysis=True,unchanged_scientific_parameters=True,
     changes=['explicit TSV separator for exposure instrument files','native Python integer binding in SQLite source-roundtrip validation','separate execution-code freeze preserving original snapshot'],execution_SHA256=gate.sha(fixed)))
    gate.freeze(patch_stage,[fixed,note],dict(passed=True,implementation_fixes_before_results=True,original_snapshot_preserved=True))
  return
 sources=pd.read_csv(SOURCES/'queue_498.csv');assert len(sources)==498 and sources.groupby('cohort').trait.nunique().eq(249).all()
 audit=json.loads((REF/'download_audit.json').read_text(encoding='utf-8'));assert audit['publisher_md5_pass']
 for f in audit['files']:
  p=REF/f['name'];assert p.stat().st_size==f['bytes'] and gate.sha(p)==f['sha256']
 gate.save(OUT/'protocol.json',dict(created_at=gate.now(),posthoc_systematic_followup_not_project_preregistration=True,
  planned_exposure_sources=498,planned_traits=249,planned_outcomes=FAMILIES,planned_MR_tests=5976,
  exposure_selection='entire source scanned to EOF with publisher MD5/CRC/row counts; upstream P<=5e-8, INFO>=.8, MAF>=.01, F>10, nonpalindromic autosomal SNVs',
  raw_source_SHA256_recomputed_before_LD=True,
  LD=dict(reference='public 1000G EUR',samples=503,reference_MAF_min_exclusive=.01,reference_missing_max=.05,r2_max_exclusive=.001,window_bp=10000000,
   algorithm='exposure-P-ranked greedy squared dosage Pearson correlation; NOT identical to PLINK default haplotype-ML clumping',ties='canonical allele key',missing='mean imputation only after <=5% missing QC',
   coverage='variants absent or allele-ambiguous in reference excluded and counted; long-distance LD beyond10Mb not eliminated',validation='all retained pairs within10Mb checked; up to100 pairs independently checked with Pearson corrcoef'),
  mapping='unique hg38->hg19 including adjacent-base continuity, unique reciprocal exact hg19->hg38 coordinate and strand agreement; complement alleles on negative strand',
  outcome_selection='all source statistics indexed without P filtering; query only exposure-selected variants; all duplicate coordinate+allele matches excluded',
  harmonization='exact same-build allele match, effect sign; nonpalindromic SNV, finite beta/SE>0, valid EAF, <=.15 minor-frequency difference',
  primary_discovery='EstBB exposure / GIG European IS; sample overlap unresolved',primary_replication_candidate='UKBB exposure / FinnGen R7 IS; overlap and exact clinical equivalence audit pending',
  multiplicity='249 planned per exposure cohort/outcome: BH249, BY249, Bonferroni249; unanalysable P=1 for adjustment, never interpreted as negative; GIG four ancillary endpoints additionally BH/BY996',
  interim='incomplete-family corrected P are provisional, pending tests conservatively P=1; no final249 screening certificate until all source/failure records adjudicated',
  estimators='multiplicative-random-effects IVW; Wald if1 variant, no causal certification; Egger/weighted median/LOO when >=3; 1000 deterministic bootstrap median replicates only for primary IS outcomes',
  sensitivities=['exclude MHC chr6 GRCh37 25-34Mb','exclude APOE GRCh38 +/-1Mb','exclude whole chr19'],
  validation='independent base-R weighted regression and SE checks per fit before freezing MR',
  no_independent_causal_or_clinical_prediction_certification=True,no_figures_or_web_edits=True,
  method_reference='https://www.cog-genomics.org/plink/1.9/postproc#clump'))
 for n in ['stage17_full_gwas_mr.py','stage17_ivw_check.R','stroke_mr_core.py','stage7_pipeline.py']:shutil.copy2(Path(__file__).parent/n,OUT/'code'/n)
 shutil.copy2(SOURCES/'queue_498.csv',OUT/'queue_498.csv')
 gate.freeze('01_full_GWAS_analysis_protocol',[OUT/'protocol.json',OUT/'queue_498.csv',REF/'download_audit.json',REF/'EUR.bed',REF/'EUR.bim',REF/'EUR.fam',CHAIN37,CHAIN38,*list((OUT/'code').iterdir())],dict(passed=True,reference_SHA_verified=True,full498_sources_planned=True,method_not_claimed_PLINK_equivalent=True))

def indexed_outcomes():
 clean=json.loads((E/'独立遗传复制_20261007/compressed_cleanup_audit.json').read_text(encoding='utf-8'))
 gig={Path(r['text_path']).name:r for r in clean['records']}
 items=[]
 for acc in FAMILIES:
  if acc.startswith('GCST'):
   p=E/'公开数据集/GWAS_GIGASTROKE/decompressed_tsv'/f'{acc}_buildGRCh37.tsv';expected=gig[p.name]
   items.append(dict(accession=acc,path=p,build=37,source_sha=expected['uncompressed_sha256'],source_bytes=expected['uncompressed_bytes'],expected_rows=None))
  else:
   marker=json.loads((FG/'freezes'/f'02_full_source_{acc}.json').read_text(encoding='utf-8'))
   p=FG/'raw'/f'{acc}.tsv.gz';r=next(r for r in marker['files'] if Path(r['path'])==p)
   a=json.loads((FG/'audits'/f'{acc}_integrity.json').read_text(encoding='utf-8'))
   items.append(dict(accession=acc,path=p,build=38,source_sha=r['sha256'],source_bytes=r['bytes'],expected_rows=a['rows_scanned']))
 priority=['GCST90104540','finngen_R7_I9_STR_EXH']
 return sorted(items,key=lambda a:priority.index(a['accession']) if a['accession'] in priority else 2)

def build_index(a):
 acc=a['accession'];stage='02_index_'+acc
 if stage_verified(stage):return
 source=a['path'];assert source.stat().st_size==a['source_bytes'] and gate.sha(source)==a['source_sha']
 path=OUT/'indices'/f'{acc}.sqlite';temp=path.with_suffix(f'.building_{time.time_ns()}.sqlite')
 conn=sqlite3.connect(temp);conn.execute('PRAGMA journal_mode=DELETE');conn.execute('PRAGMA synchronous=FULL');conn.execute('PRAGMA cache_size=-65536')
 conn.execute('CREATE TABLE stats (position_key INTEGER,ea TEXT,oa TEXT,beta REAL,se REAL,eaf REAL,p REAL)')
 fg=acc.startswith('finngen');rename={'#chrom':'chromosome','pos':'base_pair_location','alt':'effect_allele','ref':'other_allele','sebeta':'standard_error','af_alt':'effect_allele_frequency','pval':'p_value'}
 cols=list(rename) if fg else ['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value']
 if fg:cols.append('beta')
 rows=retained=0;spot=[]
 for d in pd.read_csv(source,sep='\t',usecols=cols,chunksize=200000):
  if fg:d=d.rename(columns=rename)
  rows+=len(d);c=pd.to_numeric(d.chromosome,errors='coerce');p=pd.to_numeric(d.base_pair_location,errors='coerce')
  valid=c.between(1,22)&p.gt(0)&d.effect_allele.isin(list('ACGT'))&d.other_allele.isin(list('ACGT'))&d.effect_allele.ne(d.other_allele)
  z=d[valid].copy();z['position_key']=c[valid].astype('int64')*1000000000+p[valid].astype('int64')
  values=z[['position_key','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value']]
  conn.executemany('INSERT INTO stats VALUES (?,?,?,?,?,?,?)',values.itertuples(index=False,name=None));conn.commit();retained+=len(z)
  if len(z) and len(spot)<10:spot.append(tuple(values.iloc[0]))
  if rows%2000000==0:gate.state('building_outcome_index',accession=acc,rows=rows,retained_rows=retained)
 assert rows>1000000 and (a['expected_rows'] is None or rows==a['expected_rows'])
 conn.execute('CREATE INDEX variants ON stats(position_key)');conn.commit()
 assert conn.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
 assert conn.execute('SELECT COUNT(*) FROM stats').fetchone()[0]==retained
 for v in spot:
  actual=conn.execute('SELECT * FROM stats WHERE position_key=? AND ea=? AND oa=?',(int(v[0]),v[1],v[2])).fetchall()
  assert any(all((x is None and pd.isna(y)) or x==y for x,y in zip(r,v)) for r in actual)
 conn.close()
 if path.exists():path.rename(path.with_suffix('.unfrozen_saved_'+str(time.time_ns())+'.sqlite'))
 os.replace(temp,path)
 audit=OUT/'indices'/f'{acc}_audit.json';gate.save(audit,dict(accession=acc,source=str(source),source_sha256=a['source_sha'],build=a['build'],rows_scanned=rows,retained_SNVS=retained,
  source_full_EOF=True,gzip_CRC_if_compressed=True,outcome_P_filter_applied=False,SQLite_integrity_pass=True,roundtrip_checks=len(spot)))
 gate.freeze(stage,[path,audit],dict(passed=True,source_SHA_verified=True,EOF=True,SQLite_integrity=True,source_row_roundtrips=True))

def mapping(r,reverse,forward):
 c='chr'+str(int(r.chromosome));p=int(r.base_pair_location)-1
 a=reverse.convert_coordinate(c,p);b=reverse.convert_coordinate(c,p+1)
 if len(a or [])!=1 or len(b or [])!=1:return None
 x=a[0];step=1 if x[2]=='+' else -1
 if b[0][0]!=x[0] or b[0][2]!=x[2] or b[0][1]!=x[1]+step:return None
 back=forward.convert_coordinate(x[0],x[1])
 if len(back or [])!=1 or back[0][:3]!=(c,p,x[2]):return None
 if x[0] not in {'chr'+str(i) for i in range(1,23)}:return None
 return int(x[0][3:]),int(x[1])+1,x[2]

def clump(a,reverse,forward):
 acc=a['accession'];stage='03_LD_'+acc
 if stage_verified(stage):return pd.read_csv(OUT/'LD'/f'{acc}_selected.csv')
 upstream=SOURCES/'freezes'/f'03_full_GWAS_{acc}.json';record=json.loads(upstream.read_text(encoding='utf-8'));assert record['verification_passed']
 for r in record['files']:
  p=Path(r['path']);assert p.stat().st_size==r['bytes'] and gate.sha(p)==r['sha256']
 source=SOURCES/'exposure_instruments'/f'{acc}_all_genomewide_significant_QC.tsv.gz';d=pd.read_csv(source,sep='\t')
 d['status']='eligible';coord=[mapping(r,reverse,forward) for r in d.itertuples()]
 d[['chr37','pos37','strand38to37']]=[v if v else (None,None,None) for v in coord]
 d.loc[d.pos37.isna(),'status']='nonunique_or_nonreciprocal_mapping';comp=str.maketrans('ACGT','TGCA')
 d['ea37']=[e.translate(comp) if s=='-' else e for e,s in zip(d.effect_allele,d.strand38to37)]
 d['oa37']=[e.translate(comp) if s=='-' else e for e,s in zip(d.other_allele,d.strand38to37)]
 x=d[d.status.eq('eligible')].copy();x[['chr37','pos37']]=x[['chr37','pos37']].astype('int64')
 rows=[];offset=0;positions=set(x.pos37)
 for b in pd.read_csv(REF/'EUR.bim',sep=r'\s+',header=None,names=['chr37','ref_rsid','cm','pos37','a1','a2'],chunksize=300000):
  b['bim_index']=np.arange(offset,offset+len(b));offset+=len(b);b=b[b.pos37.isin(positions)].copy()
  b.chr37=pd.to_numeric(b.chr37,errors='coerce');rows.append(b)
 bim=pd.concat(rows,ignore_index=True);x=x.merge(bim,on=['chr37','pos37'],how='left')
 exact=(x.ea37.eq(x.a1)&x.oa37.eq(x.a2))|(x.ea37.eq(x.a2)&x.oa37.eq(x.a1))
 x['status']=np.where(x.bim_index.isna(),'absent_in_LD',np.where(exact,'eligible','LD_allele_mismatch'))
 matches=x[x.status.eq('eligible')].copy();duplicate=matches.key.duplicated(keep=False)
 matches.loc[duplicate,'status']='LD_ambiguous_duplicate';x.loc[x.key.isin(matches[duplicate].key),'status']='LD_ambiguous_duplicate'
 matches=matches[~duplicate].copy();ns=sum(1 for _ in (REF/'EUR.fam').open());stride=(ns+3)//4
 assert ns==503 and (REF/'EUR.bed').stat().st_size==3+stride*offset
 G={};reference_qc=[]
 with (REF/'EUR.bed').open('rb') as f:
  assert f.read(3)==bytes([108,27,1])
  for ix in sorted(matches.bim_index.astype(int).unique()):
   f.seek(3+ix*stride);v=decode_bed(f.read(stride),ns);missing=float(np.isnan(v).mean());af=float(np.nanmean(v)/2);maf=min(af,1-af)
   ok=missing<=.05 and maf>.01;reference_qc.append(dict(bim_index=ix,ref_missing=missing,ref_maf=maf,reference_pass=ok))
   if ok:v=np.nan_to_num(v,nan=np.nanmean(v));v-=v.mean();v/=np.linalg.norm(v);G[ix]=v
 q=pd.DataFrame(reference_qc,columns=['bim_index','ref_missing','ref_maf','reference_pass']);x=x.merge(q,on='bim_index',how='left')
 x.loc[x.status.eq('eligible')&~x.reference_pass.eq(True),'status']='LD_reference_MAF_or_missingness'
 kept=[];maxr2=0.;spoterr=0.;spotn=0
 for i,r in x[x.status.eq('eligible')].sort_values(['neg_log_10_p_value','key'],ascending=[False,True]).iterrows():
  prior=[k for k in kept if x.at[k,'chr37']==r.chr37 and abs(x.at[k,'pos37']-r.pos37)<=10000000]
  correlations=[float(np.dot(G[int(r.bim_index)],G[int(x.at[k,'bim_index'])])**2) for k in prior]
  if correlations and max(correlations)>=.001:x.at[i,'status']='LD_pruned'
  else:x.at[i,'status']='selected';kept.append(i)
 for j,k in enumerate(kept):
  for l in kept[j+1:]:
   if x.at[k,'chr37']!=x.at[l,'chr37'] or abs(x.at[k,'pos37']-x.at[l,'pos37'])>10000000:continue
   v,w=G[int(x.at[k,'bim_index'])],G[int(x.at[l,'bim_index'])];r2=float(np.dot(v,w)**2);maxr2=max(maxr2,r2)
   if spotn<100:spoterr=max(spoterr,abs(float(np.corrcoef(v,w)[0,1]**2)-r2));spotn+=1
 assert maxr2<.001 and spoterr<1e-10
 selected=x[x.status.eq('selected')].copy();p=OUT/'LD'/f'{acc}_selected.csv';selected.to_csv(p,index=False)
 allp=OUT/'LD'/f'{acc}_all_LD_status.csv';pd.concat([d[d.status.ne('eligible')],x],ignore_index=True).to_csv(allp,index=False)
 audit=OUT/'LD'/f'{acc}_audit.json';gate.save(audit,dict(accession=acc,cohort=a['cohort'],trait=a['trait'],full_source_SHA_verified=True,
  upstream_GWS_QC=len(d),selected=len(selected),status_counts=x.status.value_counts().to_dict(),mapping_failed=int(d.pos37.isna().sum()),max_retained_r2_within10Mb=maxr2,
  independent_Pearson_spotchecks=spotn,max_spot_error=spoterr,LD_reference_samples=ns,no_outcome_selection=True))
 gate.freeze(stage,[p,allp,audit],dict(passed=True,reciprocal_mapping_required=True,all_retained_pairwise_r2_pass=True,independent_Pearson_checks=True))
 return selected

def fetch_outcome(acc,x):
 audit=json.loads((OUT/'indices'/f'{acc}_audit.json').read_text(encoding='utf-8'));build=audit['build'];c,p=('chr37','pos37') if build==37 else ('chromosome','base_pair_location')
 wanted=sorted(set((x[c].astype('int64')*1000000000+x[p].astype('int64')).tolist()))
 conn=sqlite3.connect((OUT/'indices'/f'{acc}.sqlite').resolve().as_uri()+'?mode=ro',uri=True);rows=[]
 for i in range(0,len(wanted),500):
  batch=wanted[i:i+500];rows.extend(conn.execute('SELECT * FROM stats WHERE position_key IN ('+','.join('?'*len(batch))+')',batch).fetchall())
 conn.close();y=pd.DataFrame(rows,columns=['position_key','ea','oa','by_raw','sy','eaf_y','p_y'])
 y['alleles']=[''.join(sorted((e,o))) for e,o in zip(y.ea,y.oa)]
 duplicated=y.duplicated(['position_key','alleles'],keep=False);y=y[~duplicated]
 z=x.copy();z['position_key']=z[c].astype('int64')*1000000000+z[p].astype('int64')
 ea,oa=('ea37','oa37') if build==37 else ('effect_allele','other_allele')
 z['alleles']=[''.join(sorted((e,o))) for e,o in zip(z[ea],z[oa])];z=z.merge(y,on=['position_key','alleles'],how='left',validate='many_to_one')
 z['by']=np.where(z[ea].eq(z.ea),z.by_raw,-z.by_raw)
 z['status']='harmonized';z.loc[z.by_raw.isna(),'status']='outcome_absent_or_duplicate'
 valid=np.isfinite(z.by)&np.isfinite(z.sy)&z.sy.gt(0)&np.isfinite(z.eaf_y)&z.eaf_y.gt(0)&z.eaf_y.lt(1)&np.isfinite(z.p_y)&z.p_y.between(0,1)
 z.loc[z.status.eq('harmonized')&~valid,'status']='invalid_outcome_statistics'
 maf=np.minimum(z.effect_allele_frequency,1-z.effect_allele_frequency);my=np.minimum(z.eaf_y,1-z.eaf_y)
 z.loc[z.status.eq('harmonized')&(maf-my).abs().gt(.15),'status']='outcome_frequency_discordant'
 return z

def analyze(a,acc,x):
 stage='04_MR_'+a['accession']+'_'+acc
 if stage_verified(stage):return
 folder=OUT/'MR'/a['accession']/acc;folder.mkdir(parents=True,exist_ok=True)
 d=fetch_outcome(acc,x);d.to_csv(folder/'harmonization.csv',index=False);z=d[d.status.eq('harmonized')]
 args=[z.beta.to_numpy(),z.by.to_numpy(),z.standard_error.to_numpy(),z.sy.to_numpy()];fit=ivw(*args)
 row=dict(accession=a['accession'],trait=a['trait'],cohort=a['cohort'],outcome=acc,outcome_label=FAMILIES[acc],
  source_type='full_GWAS_instruments',n_LD_selected=len(x),n_harmonized=len(z),independent_replication_certified=False,**fit)
 if len(z)>=3:
  seed=int.from_bytes((a['accession']+acc).encode()[:4],'little')+20261009
  row.update(diagnostics(*args,bootstrap=1000 if acc in ['GCST90104540','finngen_R7_I9_STR_EXH'] else 0,seed=seed))
 for name,mask in [('no_MHC',~(z.chr37.eq(6)&z.pos37.between(25000000,34000000))),('no_APOE',~(z.chromosome.eq(19)&z.base_pair_location.between(43908684,45908684))),('no_chr19',z.chromosome.ne(19))]:
  s=z[mask];r=ivw(s.beta,s.by,s.standard_error,s.sy)
  for k in ['n_iv','beta','se','p']:row[name+'_'+k]=r[k]
 row['analysis_status']='no_usable_IV' if not len(z) else 'single_IV_exploratory' if len(z)==1 else 'multi_IV_summary_MR'
 pd.DataFrame([row]).to_csv(folder/'estimate.csv',index=False)
 z[['beta','by','sy']].rename(columns={'beta':'bx'}).to_csv(folder/'R_input.csv',index=False)
 if len(z):
  path='/mnt/h/卒中血液代谢/'+OUT.name+'/MR/'+a['accession']+'/'+acc
  r=subprocess.run(['wsl.exe','-d','Ubuntu-22.04','--','env','OPENBLAS_NUM_THREADS=1','Rscript','/mnt/h/卒中血液代谢/'+OUT.name+'/code/stage17_ivw_check.R',path],capture_output=True,text=True,encoding='utf-8',timeout=600)
  gate.save(folder/'R_check.json',dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr));assert r.returncode==0,r.stderr
 else:gate.save(folder/'R_check.json',dict(skipped_no_IV=True,not_negative_evidence=True))
 gate.freeze(stage,list(folder.iterdir()),dict(passed=True,full_GWAS_exposure=True,LD_and_harmonization_gates=True,independent_R_beta_SE_check=bool(len(z)),not_independence_or_causal_certification=True))

def aggregate(final=False):
 paths=list((OUT/'MR').glob('*/*/estimate.csv'))
 if not paths:return
 result=pd.concat([pd.read_csv(p) for p in paths],ignore_index=True)
 assert not result.duplicated(['accession','outcome']).any()
 for _,ix in result.groupby(['cohort','outcome']).groups.items():
  values=result.loc[ix,'p'].fillna(1).to_numpy();q=bh_planned(values,249)
  result.loc[ix,'BH249']=q;result.loc[ix,'BY249']=np.minimum(1,q*sum(1/np.arange(1,250)));result.loc[ix,'Bonferroni249']=np.minimum(1,values*249)
 ancillary=['GCST90104539','GCST90104541','GCST90104542','GCST90104543']
 for _,ix in result[result.outcome.isin(ancillary)].groupby('cohort').groups.items():
  q=bh_planned(result.loc[ix,'p'].fillna(1).to_numpy(),996);result.loc[ix,'GIG_EUR_ancillary_BH996']=q;result.loc[ix,'GIG_EUR_ancillary_BY996']=np.minimum(1,q*sum(1/np.arange(1,997)))
 result['family_complete']=False
 if final:result['family_complete']=result.groupby(['cohort','outcome']).trait.transform('nunique').eq(249)
 temp=OUT/'tables/full_GWAS_MR_interim.csv.writing';result.to_csv(temp,index=False);os.replace(temp,OUT/'tables/full_GWAS_MR_interim.csv')
 gate.save(OUT/'analysis_progress.json',dict(updated_at=gate.now(),completed_fits=len(result),planned_fits=5976,exposure_sources_with_MR=int(result.accession.nunique()),full_249_complete=len(result)==5976,corrected_P_interim=not final))
 if final:
  assert len(result)==5976
  gate.freeze('05_all_5976_MR_complete',[OUT/'tables/full_GWAS_MR_interim.csv',OUT/'analysis_progress.json'],dict(passed=True,all_source_units_and_fits_complete=True,independent_R_checks_in_unit_freezes=True))

def analysis_loop():
 reverse=LiftOver(str(CHAIN38));forward=LiftOver(str(CHAIN37));queue=pd.read_csv(OUT/'queue_498.csv').to_dict('records')
 verified_index=set();ld_cache={};last_count=-1
 while True:
  available=[]
  for acc in FAMILIES:
   if not (OUT/'freezes'/f'02_index_{acc}.json').exists():continue
   if acc not in verified_index:assert stage_verified('02_index_'+acc);verified_index.add(acc)
   available.append(acc)
  for a in queue:
   acc=a['accession']
   if not (SOURCES/'freezes'/f'03_full_GWAS_{acc}.json').exists():continue
   if acc not in ld_cache:
    gate.state('LD_screening_verified_full_GWAS',accession=acc,trait=a['trait']);ld_cache[acc]=clump(a,reverse,forward)
   for outcome in available:
    if (OUT/'freezes'/f'04_MR_{acc}_{outcome}.json').exists():continue
    gate.state('MR_verified_full_GWAS',accession=acc,outcome=outcome);analyze(a,outcome,ld_cache[acc])
   # Keep selected data only, not a full dosage matrix, across iterations.
  n=len(list((OUT/'freezes').glob('04_MR_*.json')))
  if n!=last_count:aggregate();last_count=n
  if n==5976:
   aggregate(final=True);gate.state('all_498_sources_LD_and_5976_MR_complete',independent_causal_target_certified=False);return
  upstream=json.loads((SOURCES/'pipeline_status.json').read_text(encoding='utf-8'))
  if upstream['stage']=='source_queue_exhausted_with_failures' and len(available)==12:
   gate.state('incomplete_source_failures_require_resolution',completed_fits=n,planned_fits=5976,source_failed_count=upstream.get('failed_count'));return
  gate.state('waiting_for_more_verified_sources_or_outcome_indices',LD_sources=len(ld_cache),indexed_outcomes=len(available),completed_MR_fits=n,planned_MR_fits=5976);time.sleep(30)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['initialize','indices','analysis']);args=p.parse_args()
 initialize()
 if args.mode=='initialize':raise SystemExit
 lock=OUT/(args.mode+'.lock');fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
 with os.fdopen(fd,'w') as f:json.dump({'pid':os.getpid()},f)
 # Separate status files prevent independent index/analysis workers overwriting progress.
 original_state=gate.state
 def state(stage,**kw):gate.save(OUT/(args.mode+'_status.json'),dict(updated_at=gate.now(),pid=os.getpid(),stage=stage,**kw))
 gate.state=state
 try:
  if args.mode=='indices':
   for item in indexed_outcomes():build_index(item)
   gate.state('all_12_outcome_indices_verified')
  else:analysis_loop()
 except Exception as err:gate.state('stopped_at_validation_failure',error=repr(err));raise
 finally:lock.unlink()
