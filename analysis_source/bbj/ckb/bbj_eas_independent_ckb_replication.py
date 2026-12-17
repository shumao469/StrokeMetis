#!/usr/bin/env python3
"""Ancestry-matched BBJ-NMR instrument selection with an independent CKB I63 outcome."""
import csv, gzip, hashlib, json, math, os, pathlib, subprocess, sys, time, traceback
from collections import defaultdict

ROOT=pathlib.Path('/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202')
BASE=ROOT/'57_BBJ_CKB_independent_replication_20261210'
OUT=ROOT/'61_BBJ_EAS_instruments_CKB_replication_20261211'
DOWNLOAD=BASE/'downloads'
FREEZE=BASE/'bbj_download_freeze.json'
MANIFEST=BASE/'download_manifest.json'
CKB=ROOT/'42_CKB_I63_authorized_extract_20261209'/'i63.tsv'
CKB_AUDIT=ROOT/'42_CKB_I63_authorized_extract_20261209'/'extraction_integrity.json'
EAS=ROOT/'44_CKB_EAS_LD_audit_20261209'/'reference'/'EAS'
PLINK=ROOT/'51_BP_LD_clumping_preflight_20261210'/'plink_pkg'/'usr'/'lib'/'debian-med'/'bin'/'plink1.9'
CANDS=['ApoB_by_ApoA1','HDL_C','L_VLDL_FC_pct','M_HDL_CE','M_HDL_C','M_HDL_L','S_HDL_PL_pct','S_VLDL_CE_pct','XS_VLDL_FC_pct']
CW={r['StrokeMetisTrait']:r for r in csv.DictReader(open(BASE/'BBJ_11_target_crosswalk.csv',encoding='utf-8-sig'))}
T0=time.time(); PHASE='preflight'

def now(): return time.strftime('%Y-%m-%dT%H:%M:%S%z')
def write_json(p,obj):
 p.parent.mkdir(parents=True,exist_ok=True); tmp=p.with_name(p.name+f'.tmp.{os.getpid()}')
 with open(tmp,'w',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2);f.flush();os.fsync(f.fileno())
 os.replace(tmp,p)
def progress(stage,status='running',**kw):
 global PHASE;PHASE=stage
 state={'stage':stage,'status':status,'updated':now(),'elapsed_seconds':round(time.time()-T0,1),'worker_pid':os.getpid(),**kw}
 write_json(OUT/'progress.json',state)
 try:
  rootstate=json.loads((BASE/'progress.json').read_text(encoding='utf-8-sig'));rootstate['BBJ_EAS_CKB_independent_replication']=state;write_json(BASE/'progress.json',rootstate)
 except Exception:pass
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def clean_chr(x):return str(x).replace('chr','').replace('CHR','').strip()
def allele_pair(a,b):return tuple(sorted((str(a).upper(),str(b).upper())))
def holm(ps):
 ix=sorted(range(len(ps)),key=lambda i:ps[i]); out=[1.0]*len(ps);run=0.0
 for rank,i in enumerate(ix):run=max(run,(len(ps)-rank)*ps[i]);out[i]=min(1.0,run)
 return out
def pnorm(z):return math.erfc(abs(z)/math.sqrt(2.0))
def lower_resources():
 try:
  os.nice(10); cores=sorted(os.sched_getaffinity(0)); core=cores[1] if len(cores)>1 else cores[0];os.sched_setaffinity(0,{core})
  return {'nice':10,'cpu_affinity':[core]}
 except Exception as e:raise RuntimeError(f'Could not lower scanner priority/affinity: {e}')

def select_bbj_gws():
 global PHASE
 frozen=json.loads(FREEZE.read_text(encoding='utf-8-sig')); dm=json.loads(MANIFEST.read_text(encoding='utf-8-sig'))
 if frozen.get('status')!='complete_frozen':raise RuntimeError('BBJ download freeze is not complete_frozen')
 frozen_items=frozen.get('items',[]); frozen_byacc={str(x.get('accession',x.get('Accession',''))):x for x in frozen_items}
 if len(frozen_byacc)!=11:raise RuntimeError(f'Expected 11 frozen BBJ files, found {len(frozen_byacc)}')
 fitems=dm.get('items',[]); byacc={str(x.get('accession',x.get('Accession',''))):x for x in fitems}
 results={}; nrows={}
 for it,trait in enumerate(CANDS,1):
  meta=CW[trait]; acc=meta['Accession']; path=DOWNLOAD/f'{acc}.tsv.gz'
  item=byacc.get(acc)
  if not item or not path.is_file() or path.stat().st_size!=int(item['expected_bytes']):raise RuntimeError(f'Frozen BBJ file missing/size mismatch: {acc}')
  if item.get('md5_expected','').lower()!=meta['DataMD5'].lower():raise RuntimeError(f'BBJ MD5 crosswalk mismatch: {acc}')
  frozen_item=frozen_byacc.get(acc)
  if not frozen_item or frozen_item.get('status')!='verified' or frozen_item.get('gzip_crc_verified') is not True or frozen_item.get('md5','').lower()!=meta['DataMD5'].lower():raise RuntimeError(f'BBJ item did not pass frozen MD5/gzip CRC audit: {acc}')
  chosen=[];rows=0
  with gzip.open(path,'rt',encoding='utf-8',errors='strict',newline='') as f:
   rd=csv.DictReader(f,delimiter='\t');req={'chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','info'}
   if not req.issubset(set(rd.fieldnames or [])):raise RuntimeError(f'{acc} missing required GWAS fields {req-set(rd.fieldnames or [])}')
   for r in rd:
    rows+=1
    try:
     ch=int(clean_chr(r['chromosome']));pos=int(float(r['base_pair_location']));beta=float(r['beta']);se=float(r['standard_error']);eaf=float(r['effect_allele_frequency']);p=float(r['p_value']);info=float(r['info'])
    except (ValueError,TypeError):continue
    ea=r['effect_allele'].upper();oa=r['other_allele'].upper()
    if ch<1 or ch>22 or ea not in 'ACGT' or oa not in 'ACGT' or ea==oa:continue
    if not all(map(math.isfinite,(beta,se,eaf,p,info))) or se<=0 or p<0 or p>=5e-8 or eaf<.01 or eaf>.99 or info<.8:continue
    chosen.append({'trait':trait,'accession':acc,'chr':str(ch),'pos':str(pos),'ea':ea,'oa':oa,'beta':beta,'se':se,'eaf':eaf,'p':p,'info':info,'rsid':''})
    if rows%1000000==0:progress('BBJ_NMR_exposure_GWS_scan',completed=it-1,planned=9,current=trait,rows_scanned_current=rows,rows_per_source_expected=11267443,selected_GWS=len(chosen),message='Reading verified BBJ NMR GWAS; instrument selection does not inspect CKB outcome.')
  nrows[trait]=rows;results[trait]=chosen
  progress('BBJ_NMR_exposure_GWS_scan',completed=it,planned=9,current=trait,rows_scanned_current=rows,rows_per_source_expected=11267443,selected_GWS=len(chosen))
 return results,nrows

def map_to_eas_panel(candidates):
 # Exact GRCh37 coordinate + unordered allele mapping; retain only unique records in the frozen Japanese LD panel.
 lookup=defaultdict(list)
 wanted={(r['chr'],r['pos'],allele_pair(r['ea'],r['oa'])) for rr in candidates.values() for r in rr}
 bim=pathlib.Path(str(EAS)+'.bim')
 if not bim.is_file():raise FileNotFoundError(f'EAS LD BIM missing: {bim}')
 with open(bim,encoding='ascii') as f:
  for line in f:
   q=line.split()
   if len(q)<6:continue
   key=(clean_chr(q[0]),q[3],allele_pair(q[4],q[5]))
   if key in wanted:lookup[key].append({'rsid':q[1],'chr':key[0],'pos':key[1],'a1':q[4].upper(),'a2':q[5].upper()})
 for trait,rr in candidates.items():
  for r in rr:
   hits=lookup.get((r['chr'],r['pos'],allele_pair(r['ea'],r['oa'])),[])
   if len(hits)==1:r['rsid']=hits[0]['rsid']
  candidates[trait]=[r for r in rr if r['rsid']]
 return candidates,lookup

def clump(candidates):
 clumped={};audits=[]
 for i,trait in enumerate(CANDS,1):
  rows=candidates[trait];wdir=OUT/'clump'/trait;wdir.mkdir(parents=True,exist_ok=True)
  if len(rows)<3:clumped[trait]=[];audits.append({'trait':trait,'status':'fewer_than_3_exact_EAS_panel_GWS_variants','gws':len(rows),'leads':0});progress('BBJ_EAS_LD_clumping',completed=i,planned=9,current=trait,trait_results=audits);continue
  inp=wdir/'bbj_eas_gws.tsv'
  with open(inp,'w',newline='') as f:
   wr=csv.writer(f,delimiter='\t');wr.writerow(['SNP','P']);wr.writerows((r['rsid'],f'{r["p"]:.14g}') for r in rows)
  cmd=[str(PLINK),'--bfile',str(EAS),'--clump',str(inp),'--clump-snp-field','SNP','--clump-field','P','--clump-p1','5e-8','--clump-p2','5e-8','--clump-r2','0.001','--clump-kb','10000','--threads','1','--memory','2048','--out',str(wdir/'bbj_eas')]
  cp=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
  (wdir/'plink.log').write_text(cp.stdout,encoding='utf-8')
  if cp.returncode or not (wdir/'bbj_eas.clumped').is_file():raise RuntimeError(f'PLINK clumping failed for {trait}: {cp.returncode}')
  ids=[]
  for line in (wdir/'bbj_eas.clumped').read_text(encoding='utf-8').splitlines()[1:]:
   q=line.split()
   if len(q)>=3 and q[2]!='NONE':ids.append(q[2])
  byrs={r['rsid']:r for r in rows};leads=[byrs[x] for x in ids if x in byrs];clumped[trait]=leads
  audits.append({'trait':trait,'status':'clumped' if len(leads)>=3 else 'below_minimum_3','gws':len(rows),'leads':len(leads),'lead_rsids':ids})
  progress('BBJ_EAS_LD_clumping',completed=i,planned=9,current=trait,trait_results=audits)
 return clumped,audits

def scan_ckb(clumped):
 needs={(r['chr'],r['pos'],allele_pair(r['ea'],r['oa'])) for rr in clumped.values() for r in rr}
 bypos=defaultdict(set)
 for ch,pos,pair in needs:bypos[(ch,pos)].add(pair)
 hits=defaultdict(list);rows=0;started=time.time()
 with open(CKB,encoding='utf-8',newline='') as f:
  rd=csv.DictReader(f,delimiter='\t');req={'chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency'}
  if not req.issubset(set(rd.fieldnames or [])):raise RuntimeError(f'CKB I63 schema missing {req-set(rd.fieldnames or [])}')
  for r in rd:
   rows+=1
   try:ch=clean_chr(r['chromosome']);pos=str(int(float(r['base_pair_location'])))
   except Exception:continue
   pair=allele_pair(r['effect_allele'],r['other_allele'])
   if pair not in bypos.get((ch,pos),set()):continue
   hits[(ch,pos,pair)].append(r)
   if rows%500000==0:
    rate=rows/max(time.time()-started,1);progress('CKB_I63_exact_harmonization',completed=rows,planned='full CKB summary',rows_scanned=rows,rows_per_second=rate,matched_keys=len(hits),eta_seconds=None)
 return hits,rows

def estimate(clumped,ckb_hits):
 variants=[];results=[]
 for trait in CANDS:
  harmon=[];miss=ambig=palwarn=0
  for x in clumped.get(trait,[]):
   k=(x['chr'],x['pos'],allele_pair(x['ea'],x['oa']));found=ckb_hits.get(k,[])
   if not found:miss+=1;continue
   if len(found)!=1:ambig+=1;continue
   y=found[0];ea,oa=x['ea'],x['oa'];cea=y['effect_allele'].upper();coa=y['other_allele'].upper()
   if allele_pair(ea,oa)!=allele_pair(cea,coa):ambig+=1;continue
   bx=float(x['beta']);by=float(y['beta']);se_x=float(x['se']);se_y=float(y['standard_error'])
   eafx=float(x['eaf']);eafy=float(y['effect_allele_frequency'])
   if cea==oa:by=-by;eafy=1-eafy
   if not all(map(math.isfinite,(bx,by,se_x,se_y,eafx,eafy))) or se_x<=0 or se_y<=0:ambig+=1;continue
   fd=abs(eafx-eafy);pal=allele_pair(ea,oa) in (('A','T'),('C','G'))
   if pal and fd>.10:ambig+=1;continue
   if fd>.15:palwarn+=1
   rec={'trait':trait,'rsid':x['rsid'],'chr37':x['chr'],'pos37':x['pos'],'ea':ea,'oa':oa,'beta_BBJ':bx,'se_BBJ':se_x,'eaf_BBJ':eafx,'beta_CKB_I63':by,'se_CKB_I63':se_y,'eaf_CKB_aligned':eafy,'eaf_abs_difference':fd,'palindromic':pal,'F_BBJ':(bx/se_x)**2,'p_BBJ':x['p'],'p_CKB':y.get('p_value','')}
   harmon.append(rec);variants.append(rec)
  n=len(harmon);meanF=sum(r['F_BBJ'] for r in harmon)/n if n else float('nan');minF=min((r['F_BBJ'] for r in harmon),default=float('nan'))
  status='estimable' if n>=3 and meanF>=10 else ('fewer_than_3_exact_instruments' if n<3 else 'mean_F_below_10')
  beta=se=lo=hi=p=q=float('nan');odds=float('nan')
  if status=='estimable':
   ws=[1/r['se_CKB_I63']**2 for r in harmon];den=sum(w*r['beta_BBJ']**2 for w,r in zip(ws,harmon))
   if den<=0:status='singular_IVW_information'
   else:
    beta=sum(w*r['beta_BBJ']*r['beta_CKB_I63'] for w,r in zip(ws,harmon))/den
    q=sum(w*(r['beta_CKB_I63']-beta*r['beta_BBJ'])**2 for w,r in zip(ws,harmon));df=n-1
    se=math.sqrt(max(1.,q/df)/den);lo=beta-1.959963984540054*se;hi=beta+1.959963984540054*se;p=pnorm(beta/se);odds=math.exp(beta) if abs(beta)<700 else float('inf')
  results.append({'trait':trait,'status':status,'BBJ_GWS_EAS_clumped_n':len(clumped.get(trait,[])),'BBJ_CKB_exact_n':n,'mean_F_BBJ':meanF,'minimum_F_BBJ':minF,'missing_CKB':miss,'ambiguous_or_palindromic_excluded':ambig,'EAF_difference_gt_0.15':palwarn,'beta_IVW_multiplicative_random_effects':beta,'se':se,'ci95_low':lo,'ci95_high':hi,'OR':odds,'OR95_low':math.exp(lo) if math.isfinite(lo) else float('nan'),'OR95_high':math.exp(hi) if math.isfinite(hi) else float('nan'),'Q':q,'Q_df':n-1 if n else 0,'p':p})
 progress('BBJ_EAS_to_CKB_I63_estimates',completed=len(results),planned=9,current=trait,estimable=sum(r['status']=='estimable' for r in results))
 adj=holm([r['p'] if math.isfinite(r['p']) else 1.0 for r in results])
 for r,a in zip(results,adj):r['holm_9']=a
 return variants,results

def write_csv(path,rows):
 path.parent.mkdir(parents=True,exist_ok=True);fields=list(dict.fromkeys(k for r in rows for k in r))
 with open(path,'w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def main():
 global PHASE
 OUT.mkdir(parents=True,exist_ok=True);resources=lower_resources()
 progress('preflight',worker=resources,planned_traits=9,outcome='CKB I63',automatic_retries=0)
 if not CKB.is_file() or CKB.stat().st_size!=544277491 or not CKB_AUDIT.is_file() or not FREEZE.is_file() or not PLINK.is_file() or not pathlib.Path(str(EAS)+'.bim').is_file():raise FileNotFoundError('One or more frozen BBJ/CKB/EAS LD sources are missing or have changed size')
 ckb_audit=json.loads(CKB_AUDIT.read_text(encoding='utf-8-sig'))
 if ckb_audit.get('member_sha256')!='7daeab7bcb880a639965e76428a4546befe435132ce10adc076287cafe788ad9' or ckb_audit.get('member_bytes_written')!=CKB.stat().st_size:raise RuntimeError('CKB I63 source fails its frozen integrity record')
 protocol={'created':now(),'stage':'BBJ-derived ancestry-matched instruments to independent CKB I63 outcome','exposure_cohort':'BBJ1-180K NMR, 248-trait study; nine fixed candidates, files already MD5+gzip-CRC frozen.','outcome_cohort':'China Kadoorie Biobank I63, separate cohort, exact GWAS file already checksum-frozen.','candidate_instrument_rule':'Within each BBJ exposure summary, autosomal biallelic ACGT variants with p<5e-8, EAF 0.01-0.99, INFO>=0.8 and finite beta/SE; then exact GRCh37 position+allele matching to frozen East Asian LD panel and PLINK clumping r2=0.001/10 Mb. No CKB outcome value or p value used for instrument selection.','effect_estimator':'Random-effects IVW with CKB outcome inverse-variance weights; at least 3 exact variants and mean BBJ per-SNP F>=10; Holm across nine candidates.','important_scope':'Independent outcome cohort and ancestry-matched exposure instruments; exposure instrument discovery and beta estimation use the same BBJ exposure GWAS, so this is an outcome-independent replication, not an independent exposure-discovery cohort.','sources':{'bbj_freeze':str(FREEZE),'bbj_manifest':str(MANIFEST),'ckb_i63':str(CKB),'eas_ld_prefix':str(EAS),'plink':str(PLINK)},'cpu_policy':resources,'automatic_retries':0,'gpu':False}
 write_json(OUT/'protocol.json',protocol)
 progress('BBJ_NMR_exposure_GWS_scan',completed=0,planned=9,worker=resources)
 candidates,nrows=select_bbj_gws()
 for t,rr in candidates.items():write_csv(OUT/'BBJ_EAS_GWS'/f'{t}.csv',rr)
 write_json(OUT/'BBJ_GWS_scan.json',{'rows_scanned':nrows,'selected_GWS_count':{t:len(x) for t,x in candidates.items()},'selection_rule':protocol['candidate_instrument_rule']})
 candidates,bim_lookup=map_to_eas_panel(candidates)
 write_json(OUT/'EAS_panel_mapping_audit.json',{'gws_exact_panel_match_count':{t:len(x) for t,x in candidates.items()},'mapping':'exact GRCh37 chr-position and unordered alleles; one panel record only','panel_prefix':str(EAS)})
 clumped,clump_audit=clump(candidates)
 write_json(OUT/'EAS_clump_audit.json',{'parameters':{'p1':5e-8,'p2':5e-8,'r2':.001,'window_kb':10000},'traits':clump_audit,'outcome_data_not_used':True})
 hits,ckb_rows=scan_ckb(clumped)
 variants,results=estimate(clumped,hits)
 write_csv(OUT/'BBJ_EAS_instrument_CKB_I63_harmonized_variants.csv',variants)
 write_csv(OUT/'BBJ_EAS_instrument_CKB_I63_results.csv',results)
 safe_results=[{k:(v if not isinstance(v,float) or math.isfinite(v) else None) for k,v in r.items()} for r in results]
 output_files=['BBJ_EAS_GWS','EAS_panel_mapping_audit.json','EAS_clump_audit.json','BBJ_EAS_instrument_CKB_I63_harmonized_variants.csv','BBJ_EAS_instrument_CKB_I63_results.csv']
 summary={'stage':'BBJ-EAS exposure instruments to independent CKB I63 outcome','status':'complete_frozen','created':now(),'candidate_count':9,'BBJ_GWS_scan_rows':nrows,'CKB_I63_rows_scanned':ckb_rows,'results':safe_results,'estimable_traits':sum(r['status']=='estimable' for r in results),'holm_pass_count':sum(r['holm_9']<.05 for r in results),'independent_outcome':True,'outcome_sample_overlap_with_BBJ_exposure':'none by biobank; BBJ and CKB are separate','exposure_discovery_overlap':'BBJ instrument selection and exposure estimates come from same BBJ GWAS; report as outcome-independent replication with winner-curse risk, and retain the prior fixed-European-instrument analysis as primary cross-biobank test.','files':output_files,'automatic_retries':0}
 write_json(OUT/'freeze.json',summary)
 progress('complete_frozen',status='complete_frozen',completed=9,planned=9,estimable=summary['estimable_traits'],holm_pass_count=summary['holm_pass_count'],freeze=str(OUT/'freeze.json'),automatic_retries=0)

if __name__=='__main__':
 try:main()
 except Exception as e:
  OUT.mkdir(parents=True,exist_ok=True);progress(PHASE,status='stopped_no_retry',error=f'{type(e).__name__}: {e}',traceback=traceback.format_exc(),automatic_retries=0);raise
