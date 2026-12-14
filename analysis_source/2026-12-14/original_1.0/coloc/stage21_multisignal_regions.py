"""D regional engine: complete regional variants, four-trait matched LD, audited SuSiE-coloc."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import argparse,hashlib,json,sqlite3,subprocess,time,shutil
import numpy as np,pandas as pd
from pyliftover import LiftOver
import stage17_full_gwas_mr as m
from stage19_ad_controller import CTRL,DATA,ANALYSIS,WORK,save,now,freeze,verify
from stage20_cd_evidence import canonical
from stage4_core import coloc_abf
from stroke_mr_core import decode_bed

ROOT=CTRL/'D/regions';WINDOWS=[250000,500000,1000000];P12=[1e-6,1e-5,1e-4]
VERIFIED=set();COMP=str.maketrans('ACGT','TGCA')
def state(stage,**kw):save(ROOT/'status.json',dict(updated_at=now(),stage=stage,independent_causal_target_certified=False,**kw))
def region_id(order):return f"chr{int(order['chrom'])}_{int(order['center38'])}"
def case_id(order,outcome):return order['accession']+'__'+region_id(order)+'__'+outcome
def marker(stage):return CTRL/'freezes'/f'{stage}.json'

def initialize():
 for d in ['', 'raw','cases','logs']:(ROOT/d).mkdir(parents=True,exist_ok=True)
 if marker('D_regional_implementation').exists():verify(marker('D_regional_implementation'));return
 proof=CTRL/'tests/regional_preflight/report.json';assert proof.exists(),'Regional implementation must pass preflight before production'
 test=json.loads(proof.read_text(encoding='utf-8'));assert test['passed']
 code=ROOT/'code';code.mkdir(exist_ok=True)
 for name in ['stage21_multisignal_regions.py','stage21_multisignal_regions.R','test_stage21_regional.py','stage4_core.py','stroke_mr_core.py']:shutil.copy2(WORK/name,code/name)
 protocol=ROOT/'protocol.json';save(protocol,dict(created_at=now(),posthoc_exploratory=True,traits=['X','ApoB','TG','Y'],windows_bp=WINDOWS,p12=P12,L=[10,20],ridge=[.02,.1],
  source_variant_selection='all variants in maximal region; source EOF verified; no exposure or outcome significance filter',
  analysis_variants='autosomal nonpalindromic biallelic SNVs; INFO>=.8 and MAF>=.01 for exposures; valid finite statistics; exact reciprocal coordinate and allele agreement; ambiguous duplicates excluded',
  reference='1000G EUR503; mean-imputed dosage; MAF>.01; missing<=.05; aligned EAF discrepancy<=.15 for all four traits',
  diagnostic_gate='heuristic: >=200 SNPs, <10000 matrix limit, all qualified leads and original anchor retained; RSS_s<=.2, <=1% logLR>2/absZ>2 flags and no flagged absZ>6',
  computational_limit='>=10000 final common reference variants is resource-unresolved; never thin SNPs or lower diagnostic thresholds to pass',
  signal_matching='all primary500kb/L10/ridge.02/p12=1e-5 pairs; unique mutual CS Jaccard>=.5 matching over36 window/L/ridge/prior settings; no maxH4 selection',
  no_CS='uninformative, not negative',at_capacity='sensitivity only',failed_gate='retain diagnostics; no inference-eligible fit',
  covariance_and_independence='regional sharing does not establish lipid-independent action, no covariance or source-independence certification',
  method_sources=['https://chr1swallace.github.io/coloc/articles/a06_SuSiE.html','https://stephenslab.github.io/susieR/reference/estimate_s_rss.html','https://stephenslab.github.io/susieR/reference/kriging_rss.html']))
 freeze('D_regional_implementation',[protocol,proof,*list(code.iterdir())],dict(preflight_passed=True,original_scientific_thresholds_preserved=True))

def expanded_orders(document,source):
 result={(o['accession'],int(o['chrom']),int(o['center38'])):dict(o) for o in document['orders']}
 for a in source[source.trait.isin(['L_VLDL_FC_pct','S_VLDL_CE_pct'])].to_dict('records'):
  for r in document['old_four_regions_must_be_retained']:
   c,p=int(r['chrom']),int(r['center']);alleles=''.join(sorted(r['anchor_SNP'].split('_')[-2:]))
   k=(a['accession'],c,p)
   result.setdefault(k,dict(accession=a['accession'],trait=a['trait'],cohort=a['cohort'],chrom=c,center38=p,anchor_key=f'{c}:{p}:{alleles}',outcomes=['GCST90104540','finngen_R7_I9_STR_EXH'],prior_candidate=True))
 return sorted(result.values(),key=lambda x:(x['accession'],x['chrom'],x['center38']))

def required_extractions(orders,source):
 result={}
 for o in orders:
  cohort=source[source.cohort.eq(o['cohort'])]
  accessions=[o['accession']]+[cohort[cohort.trait.eq(t)].iloc[0].accession for t in ['ApoB','Total_TG']]
  for acc in accessions:result.setdefault(acc,{})[region_id(o)]=dict(chrom=o['chrom'],center38=o['center38'])
 return result

def extraction(acc,regions):
 stage='D_regional_extract_'+acc
 if marker(stage).exists():verify(marker(stage));return
 source_marker=DATA/'freezes'/f'03_full_GWAS_{acc}.json'
 record=verify(source_marker)
 raw=next(Path(r['path']) for r in record['files'] if r['path'].endswith('.tsv.gz') and 'all_genomewide' not in r['path'])
 audit=json.loads((DATA/'exposure_instruments'/f'{acc}_full_scan_audit.json').read_text(encoding='utf-8'))
 folder=ROOT/'raw'/acc;folder.mkdir(exist_ok=True)
 staging=folder/('extract_'+str(time.time_ns()));staging.mkdir();counts={r:0 for r in regions};rows=0
 columns=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','info','n']
 for d in pd.read_csv(raw,sep='\t',usecols=columns,chunksize=50000):
  rows+=len(d)
  for name,r in regions.items():
   z=d[d.chromosome.eq(r['chrom'])&d.base_pair_location.between(max(1,r['center38']-1000000),r['center38']+1000000)]
   if len(z):z.to_csv(staging/(name+'.tsv.gz'),sep='\t',index=False,mode='at',header=counts[name]==0,compression='gzip');counts[name]+=len(z)
  if rows%10000000==0:state('extracting_full_regional_sources',accession=acc,rows=rows)
 assert rows==audit['expected_variants']
 files=[]
 for name,count in counts.items():
  p=staging/(name+'.tsv.gz')
  if not p.exists():pd.DataFrame(columns=columns).to_csv(p,sep='\t',index=False)
  assert sum(len(z) for z in pd.read_csv(p,sep='\t',chunksize=50000))==count
  final=folder/(name+'.tsv.gz')
  if final.exists():final.rename(final.with_name(final.name+'.unfrozen_saved_'+str(time.time_ns())))
  os.replace(p,final);files.append(final)
 report=folder/'source_audit.json';save(report,dict(accession=acc,source_sha256=audit['sha256'],source_rows=rows,expected_rows=audit['expected_variants'],regions=regions,regional_rows=counts,source_and_region_gzip_EOF_pass=True,P_filter_applied=False))
 freeze(stage,files+[report,source_marker],dict(full_source_EOF=True,raw_source_SHA_verified=True,no_significance_filter=True,all_regional_row_counts_verified=True))

def clean_exposure(path,window,center):
 d=pd.read_csv(path,sep='\t');d=d[d.base_pair_location.between(max(1,center-window),center+window)].copy()
 mask=np.isfinite(d[['beta','standard_error','effect_allele_frequency','n']]).all(axis=1)&d.standard_error.gt(0)&d.n.gt(2)&d['info'].ge(.8)
 mask&=d.effect_allele.isin(list('ACGT'))&d.other_allele.isin(list('ACGT'))&d.effect_allele.ne(d.other_allele)&~(d.effect_allele+d.other_allele).isin(['AT','TA','CG','GC'])
 mask&=np.minimum(d.effect_allele_frequency,1-d.effect_allele_frequency).ge(.01)
 d=d[mask].copy();d['key']=canonical(d);d=d[~d.key.duplicated(keep=False)].copy()
 first=d.key.str[-2];sign=np.where(d.effect_allele.eq(first),1,-1)
 d.beta*=sign;d.effect_allele_frequency=np.where(sign==1,d.effect_allele_frequency,1-d.effect_allele_frequency)
 d.effect_allele=first;d.other_allele=d.key.str[-1]
 return d

def y_lead(acc,order,window,reverse,forward):
 build=37 if acc.startswith('GCST') else 38
 ends=[max(1,order['center38']-window),order['center38']+window]
 if build==37:
  points=[m.mapping(type('Coord',(),dict(chromosome=order['chrom'],base_pair_location=p))(),reverse,forward) for p in ends]
  if any(p is None for p in points) or points[0][0]!=points[1][0]:return None
  chrom=points[0][0];lo,hi=sorted(p[1] for p in points)
 else:chrom=order['chrom'];lo,hi=ends
 conn=sqlite3.connect((ANALYSIS/'indices'/f'{acc}.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
 rows=conn.execute('SELECT position_key,ea,oa,beta,se,eaf,p FROM stats WHERE position_key BETWEEN ? AND ?',(int(chrom*1000000000+lo),int(chrom*1000000000+hi))).fetchall();conn.close()
 d=pd.DataFrame(rows,columns=['position_key','ea','oa','beta','se','eaf','p'])
 for name in ['beta','se','eaf','p']:d[name]=pd.to_numeric(d[name],errors='coerce').astype(float)
 mask=np.isfinite(d[['beta','se','eaf','p']]).all(axis=1)&d.se.gt(0)&d.eaf.gt(0)&d.eaf.lt(1)&d.p.between(0,1)
 mask&=~(d.ea+d.oa).isin(['AT','TA','GC','CG'])
 d=d[mask].copy();d['alleles']=[''.join(sorted((a,b))) for a,b in zip(d.ea,d.oa)];d=d[~d.duplicated(['position_key','alleles'],keep=False)]
 if not len(d):return None
 best=d.loc[(d.beta/d.se).abs().idxmax()]
 return str(int(best.position_key))+':'+best.alleles

def prepare_window(order,outcome,source,window,folder,reverse,forward):
 target=folder/('w'+str(window));target.mkdir(exist_ok=True)
 same=source[source.cohort.eq(order['cohort'])]
 labels={'X':order['accession'],'ApoB':same[same.trait.eq('ApoB')].iloc[0].accession,'TG':same[same.trait.eq('Total_TG')].iloc[0].accession}
 tables={t:clean_exposure(ROOT/'raw'/acc/(region_id(order)+'.tsv.gz'),window,order['center38']) for t,acc in labels.items()}
 lead={t:(z.loc[(z.beta/z.standard_error).abs().idxmax(),'key'] if len(z) else None) for t,z in tables.items()}
 x=tables['X'][['key','chromosome','base_pair_location','effect_allele','other_allele']].copy()
 for t,z in tables.items():x=x.merge(z[['key','beta','standard_error','effect_allele_frequency','n']].rename(columns={'beta':'b_'+t,'standard_error':'s_'+t,'effect_allele_frequency':'f_'+t,'n':'n_'+t}),on='key',validate='one_to_one')
 mapped=[m.mapping(r,reverse,forward) for r in x.itertuples()]
 x[['chr37','pos37','strand38to37']]=[v if v else (None,None,None) for v in mapped];x=x[x.pos37.notna()].copy();x[['chr37','pos37']]=x[['chr37','pos37']].astype('int64')
 x['ea37']=[e.translate(COMP) if s=='-' else e for e,s in zip(x.effect_allele,x.strand38to37)]
 x['oa37']=[e.translate(COMP) if s=='-' else e for e,s in zip(x.other_allele,x.strand38to37)]
 x['effect_allele_frequency']=x.f_X
 x=m.fetch_outcome(outcome,x);x=x[x.status.eq('harmonized')].copy();x['b_Y']=x.by;x['s_Y']=x.sy;x['f_Y']=np.where((x.ea37 if outcome.startswith('GCST') else x.effect_allele).eq(x.ea),x.eaf_y,1-x.eaf_y)
 y_key=y_lead(outcome,order,window,reverse,forward)
 frames=[];offset=0;positions=set(x.pos37)
 for b in pd.read_csv(m.REF/'EUR.bim',sep=r'\s+',header=None,names=['chr37','ref_rsid','cm','pos37','a1','a2'],chunksize=50000):
  b['bim_index']=np.arange(offset,offset+len(b));offset+=len(b);z=b[b.pos37.isin(positions)].copy();z.chr37=pd.to_numeric(z.chr37,errors='coerce');frames.append(z)
 ref=pd.concat(frames,ignore_index=True);x=x.merge(ref,on=['chr37','pos37'],how='left')
 match=(x.ea37.eq(x.a1)&x.oa37.eq(x.a2))|(x.ea37.eq(x.a2)&x.oa37.eq(x.a1));x=x[match].copy();x=x[~x.key.duplicated(keep=False)]
 kept=[];genotypes=[];reject=[];stride=(503+3)//4
 with (m.REF/'EUR.bed').open('rb') as f:
  assert f.read(3)==bytes([108,27,1])
  for i,r in x.iterrows():
   f.seek(3+int(r.bim_index)*stride);packed=f.read(stride);v=decode_bed(packed,503)
   np.testing.assert_equal(v[:20],[{0:2.,1:np.nan,2:1.,3:0.}[(packed[j//4]>>(2*(j%4)))&3] for j in range(20)])
   missing=float(np.isnan(v).mean());af=float(np.nanmean(v)/2);reason=None
   if missing>.05 or min(af,1-af)<=.01:reason='reference_MAF_or_missingness'
   if r.ea37!=r.a1:v=2-v;af=1-af
   if any(abs(r['f_'+t]-af)>.15 for t in ['X','ApoB','TG','Y']):reason='allele_frequency_discordance'
   if reason:reject.append(dict(key=r.key,reason=reason));continue
   genotypes.append(np.nan_to_num(v,nan=np.nanmean(v)));kept.append(i)
 x=x.loc[kept].sort_values('key').copy();lookup={i:g for i,g in zip(kept,genotypes)};G=np.array([lookup[i] for i in x.index],float)
 if outcome.startswith('GCST'):
  retained_y=set((x.chr37.astype('int64')*1000000000+x.pos37.astype('int64')).astype(str)+':'+[''.join(sorted((e,o))) for e,o in zip(x.ea37,x.oa37)])
 else:retained_y=set((x.chromosome.astype('int64')*1000000000+x.base_pair_location.astype('int64')).astype(str)+':'+x.key.str[-2:])
 retained={t:bool(k and k in set(x.key)) for t,k in lead.items()};retained['Y']=bool(y_key and y_key in retained_y)
 sizes={t:float(tables[t].n.median()) if len(tables[t]) else None for t in labels}
 if outcome.startswith('GCST'):sizes['Y']=4/(1/62100+1/1234808)
 else:sizes['Y']=4/(1/16857+1/283057)
 eligible=200<=len(x)<10000;reason='eligible_for_diagnostics' if eligible else 'insufficient_common_variants' if len(x)<200 else 'resource_limit_no_downsampling'
 report=dict(window=window,qualified_exposure_variants={t:len(z) for t,z in tables.items()},shared_reference_variants=len(x),full_lead_retained=retained,
  full_qualified_lead=lead,anchor_retained=bool(order['anchor_key'] in set(x.key)),sample_size=sizes,eligible_for_model=eligible,reason=reason,
  reference_EUR_samples=503,no_P_filter=True,window_build='GRCh38 for exposures; uniquely mapped endpoint bounds for GIG')
 save(target/'coverage.json',report);pd.DataFrame(reject,columns=['key','reason']).to_csv(target/'reference_exclusions.csv',index=False)
 x.to_csv(target/'aligned.csv',index=False)
 if not eligible:return report
 centered=G-G.mean(axis=1,keepdims=True);centered/=np.linalg.norm(centered,axis=1,keepdims=True);R=centered@centered.T
 assert np.max(np.abs(R-R.T))<1e-10 and np.max(np.abs(np.diag(R)-1))<1e-10
 spots=np.unique(np.linspace(0,len(x)-1,min(20,len(x))).astype(int));assert np.max(np.abs(np.corrcoef(G[spots])-R[np.ix_(spots,spots)]))<1e-10
 np.savetxt(target/'LD.csv',R,delimiter=',',fmt='%.12g');np.savetxt(target/'spot_genotypes.csv',G[spots],delimiter=',',fmt='%.12g');np.savetxt(target/'spot_LD.csv',R[np.ix_(spots,spots)],delimiter=',',fmt='%.12g')
 rows=[]
 for t in ['X','ApoB','TG']:
  for prior in P12:
   pp,_=coloc_abf(x['b_'+t],x['s_'+t],x.b_Y,x.s_Y,p12=prior)
   rows.append(dict(trait=t,p12=prior,**{'PP'+str(i):float(p) for i,p in enumerate(pp)}))
 pd.DataFrame(rows).to_csv(target/'ABF_python.csv',index=False)
 return report

def rjob(folder,script=None,seconds=21600):
 script=script or ROOT/'code/stage21_multisignal_regions.R'
 def unix(p):return '/mnt/h/'+str(p.resolve().relative_to('H:/')).replace('\\','/')
 result=subprocess.run(['wsl.exe','-d','Ubuntu-22.04','--','timeout','--signal=TERM','--kill-after=30s',str(seconds)+'s','env','OPENBLAS_NUM_THREADS=2','OMP_NUM_THREADS=2','Rscript',unix(script),unix(folder)],capture_output=True,text=True,encoding='utf-8',timeout=seconds+120)
 save(folder/'R_run.json',dict(returncode=result.returncode,stdout=result.stdout,stderr=result.stderr));assert result.returncode==0,result.stderr
 assert (folder/'TECHNICAL_PASS').exists()

def unique_match(anchor,candidates):
 a=set(anchor['members']);scores=[len(a&set(c['members']))/len(a|set(c['members'])) for c in candidates]
 if not scores:return None,'no_credible_set'
 high=max(scores);best=[i for i,v in enumerate(scores) if abs(v-high)<1e-12]
 if high<.5:return None,'insufficient_CS_overlap'
 if len(best)!=1:return None,'ambiguous_CS_match'
 return candidates[best[0]],'matched'

def anchored_audit(folder):
 cs=json.loads((folder/'credible_sets.json').read_text(encoding='utf-8'));signals=pd.read_csv(folder/'all_signal_pairs.csv')
 groups={};index={}
 for c in cs:
  key=(int(c['window']),c['trait'],int(c['L']),float(c['ridge']));groups.setdefault(key,[]).append(c);index[key+(int(c['component']),)]=c
 primary=signals[signals.window.eq(500000)&signals.L.eq(10)&signals.ridge.eq(.02)&signals.p12.eq(1e-5)]
 rows=[];summaries=[]
 for number,a in enumerate(primary.to_dict('records')):
  ax=index[(500000,a['trait'],10,.02,int(a['idx1']))];ay=index[(500000,'Y',10,.02,int(a['idx2']))];current=[]
  assert ax['hit']==a['hit1'] and ay['hit']==a['hit2']
  for window in WINDOWS:
   for L in [10,20]:
    for ridge in [.02,.1]:
     matches=[];reasons=[]
     for anchor,t in [(ax,a['trait']),(ay,'Y')]:
      matched,why=unique_match(anchor,groups.get((window,t,L,ridge),[]))
      if matched:
       back,_=unique_match(matched,groups[(500000,t,10,.02)])
       if back is None or back['component']!=anchor['component']:matched=None;why='not_mutually_unique'
      matches.append(matched);reasons.append(why)
     for prior in P12:
      row=dict(anchor=number,trait=a['trait'],window=window,L=L,ridge=ridge,p12=prior,X_match=reasons[0],Y_match=reasons[1],inference_eligible=False,H4=None)
      if all(m is not None for m in matches):
       s=signals[signals.window.eq(window)&signals.trait.eq(a['trait'])&signals.L.eq(L)&signals.ridge.eq(ridge)&signals.p12.eq(prior)&signals.idx1.eq(matches[0]['component'])&signals.idx2.eq(matches[1]['component'])]
       assert len(s)<=1
       if len(s):row.update(inference_eligible=bool(s.iloc[0].inference_eligible),H4=float(s.iloc[0]['PP.H4.abf']))
      current.append(row);rows.append(row)
  eligible=[r['H4'] for r in current if r['inference_eligible'] and r['H4'] is not None]
  summaries.append(dict(anchor=number,trait=a['trait'],hit1=a['hit1'],hit2=a['hit2'],grid_expected=36,eligible_matched=len(eligible),H4_min=min(eligible) if eligible else None,
   H4_max=max(eligible) if eligible else None,all36_high_H4=len(eligible)==36 and min(eligible)>=.8,independent_causal_target=False))
 assert len(rows)==36*len(primary)
 save(folder/'anchored_grid.json',rows);save(folder/'anchor_summary.json',summaries)
 return dict(anchors=len(summaries),anchored_grid_rows=len(rows),all_grid_high=sum(s['all36_high_H4'] for s in summaries))

def case(order,outcome,source,reverse,forward):
 ident=case_id(order,outcome);stage='D_region_'+ident
 if marker(stage).exists():verify(marker(stage));return
 folder=ROOT/'cases'/ident;folder.mkdir(parents=True,exist_ok=True)
 config=dict(order=order,outcome=outcome,windows_bp=WINDOWS,p12=P12,L=[10,20],ridge=[.02,.1]);save(folder/'config.json',config)
 for window in WINDOWS:prepare_window(order,outcome,source,window,folder,reverse,forward)
 rjob(folder);summary=anchored_audit(folder);summary.update(independent_causal_target_certified=False,metadata_qualification_pending=True)
 save(folder/'summary.json',summary)
 freeze(stage,list(folder.rglob('*')),dict(technical_checks=True,all_windows_and_failures_retained=True,all_signal_pairs_not_max_H4=True,credible_set_anchored=True))

def run():
 initialize();orders_path=CTRL/'D/regional_work_orders.json'
 while not orders_path.exists():state('waiting_for_final_C_and_D_lipid_work_orders');time.sleep(30)
 verify(marker('D_lipid_and_remaining_regional_tasks'))
 source=pd.read_csv(ANALYSIS/'queue_498.csv');document=json.loads(orders_path.read_text(encoding='utf-8'));orders=expanded_orders(document,source)
 save(ROOT/'expanded_orders.json',orders)
 freeze('D_regional_orders',[orders_path,ROOT/'expanded_orders.json'],dict(prior_four_regions_preserved=True,all_eligible_candidates_included=True))
 for acc,regions in required_extractions(orders,source).items():extraction(acc,regions)
 reverse=LiftOver(str(m.CHAIN38));forward=LiftOver(str(m.CHAIN37));summaries=[]
 for order in orders:
  for outcome in order['outcomes']:
   state('regional_model_task',case=case_id(order,outcome));case(order,outcome,source,reverse,forward)
   summaries.append(dict(case=case_id(order,outcome),**json.loads((ROOT/'cases'/case_id(order,outcome)/'summary.json').read_text(encoding='utf-8'))))
 save(ROOT/'all_case_summaries.json',summaries)
 report=CTRL/'D/D_mechanism_and_claim_boundaries.json';save(report,dict(updated_at=now(),regional_cases=len(summaries),planned_regional_cases=sum(len(o['outcomes']) for o in orders),
  lipid_target_estimates=11952,regional_model_and_diagnostic_tasks_complete=True,independent_target_certified=False,endpoint_and_overlap_qualification_pending=True,
  conditional_covariance_unknown=True,nonsignificance_not_equivalence=True,all_cases=summaries))
 freeze('CD_compute_and_boundary_report',[report,ROOT/'all_case_summaries.json',CTRL/'D/lipid_all11952.json',CTRL/'C/exposure_replication_all249.json',CTRL/'C/final_numerical_screen_all249.json',CTRL/'C/endpoint_overlap_audit.json'],
  dict(computational_tasks_accounted_for=True,regional_failure_gates_preserved=True,not_scientific_independence_certification=True))
 state('regional_tasks_complete_with_qualification_boundaries')

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['run','initialize']);a=p.parse_args()
 if a.mode=='initialize':initialize()
 else:run()
