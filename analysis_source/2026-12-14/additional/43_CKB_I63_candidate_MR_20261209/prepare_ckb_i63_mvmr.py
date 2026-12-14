import csv, hashlib, json, math
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

base=Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202")
outdir=Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202\43_CKB_I63_candidate_MR_20261209")
outcome=Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202\42_CKB_I63_authorized_extract_20261209\i63.tsv")
qc_path=Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202\42_CKB_I63_authorized_extract_20261209\table_qc.json")
source_root=Path(r"H:\卒中血液代谢\阶段AD自动执行_20261016\D\lipid")
cov_path=Path(r"H:\卒中血液代谢\机制深化_20261102\协方差受控恢复_20261105\followon\results\final_54_covariance_sensitivities.json")
traits=['ApoB_by_ApoA1','HDL_C','L_VLDL_FC_pct','M_HDL_CE','M_HDL_C','M_HDL_L','S_HDL_PL_pct','S_VLDL_CE_pct','XS_VLDL_FC_pct']
accessions={'ApoB_by_ApoA1':'GCST90449369','HDL_C':'GCST90449383','L_VLDL_FC_pct':'GCST90449444','M_HDL_CE':'GCST90449453','M_HDL_C':'GCST90449455','M_HDL_L':'GCST90449458','S_HDL_PL_pct':'GCST90449513','S_VLDL_CE_pct':'GCST90449531','XS_VLDL_FC_pct':'GCST90449592'}
if any((outdir/x).exists() for x in ['jobs_all.json','preparation_audit.json','protocol.json']): raise SystemExit('Output collision; refusing overwrite')
qc=json.loads(qc_path.read_text(encoding='utf-8'))
if qc['rows']!=8999500 or qc['malformed_rows']!=0 or qc['numeric_issues']!={}: raise SystemExit('CKB table QC gate failed')
with outcome.open('rb') as f:
    h=hashlib.sha256()
    for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
outcome_sha=h.hexdigest()
items_by_trait={}; source_hashes={}; queries=defaultdict(list); pcor_lookup={}
cov=json.loads(cov_path.read_text(encoding='utf-8'))
for r in cov['rows']:
    if r['cohort']=='EstBB' and r['trait'] in traits:
        pcor_lookup[(r['trait'],float(r['z_threshold']))]=r
for trait in traits:
    path=source_root/accessions[trait]/'joint_selected_tools.csv'
    if not path.is_file(): raise SystemExit(f'Missing frozen tool set: {path}')
    raw=path.read_bytes(); source_hashes[accessions[trait]]=hashlib.sha256(raw).hexdigest()
    rows=[]; seen=set()
    with path.open(newline='',encoding='utf-8-sig') as f:
        rd=csv.DictReader(f)
        req={'status','reference_pass','chr37','pos37','ea37','oa37',f'bx_{trait}',f'sx_{trait}',f'af_{trait}','bx_ApoB','sx_ApoB','bx_Total_TG','sx_Total_TG'}
        if not req.issubset(set(rd.fieldnames or [])): raise SystemExit(f'Input schema mismatch {accessions[trait]}')
        for r in rd:
            if r['status']!='selected' or r['reference_pass'].lower()!='true': continue
            c=str(int(float(r['chr37']))); p=str(int(float(r['pos37']))); ea=r['ea37'].upper(); oa=r['oa37'].upper()
            k=(c,p,ea,oa)
            if k in seen: raise SystemExit(f'Duplicate selected exposure variant {trait} {k}')
            seen.add(k)
            x={
              'trait':trait,'chr':c,'pos':p,'ea':ea,'oa':oa,
              'bx_trait':float(r[f'bx_{trait}']),'sx_trait':float(r[f'sx_{trait}']),
              'af_trait':float(r[f'af_{trait}']),'bx_ApoB':float(r['bx_ApoB']),'sx_ApoB':float(r['sx_ApoB']),
              'bx_Total_TG':float(r['bx_Total_TG']),'sx_Total_TG':float(r['sx_Total_TG']),
              'key':k
            }
            if not all(math.isfinite(x[z]) for z in ['bx_trait','sx_trait','af_trait','bx_ApoB','sx_ApoB','bx_Total_TG','sx_Total_TG']) or min(x['sx_trait'],x['sx_ApoB'],x['sx_Total_TG'])<=0: raise SystemExit(f'Invalid exposure effect {trait} {k}')
            rows.append(x)
            queries[(c,p,ea,oa)].append((x,1))
            queries[(c,p,oa,ea)].append((x,-1))
    items_by_trait[trait]=rows
if len(pcor_lookup)!=len(traits)*3: raise SystemExit(f'Expected 27 frozen matrices, found {len(pcor_lookup)}')
matched=defaultdict(list); row_counts=defaultdict(int); scanned=0
with outcome.open(newline='',encoding='utf-8-sig') as f:
    rd=csv.DictReader(f,delimiter='\t')
    expected={'variant_id','chromosome','base_pair_location','other_allele','effect_allele','p_value','effect_allele_frequency','beta','standard_error'}
    if not expected.issubset(set(rd.fieldnames or [])): raise SystemExit('CKB outcome schema changed')
    for y in rd:
        scanned+=1
        c=y['chromosome'] if not y['chromosome'].isdigit() else str(int(y['chromosome']))
        p=str(int(y['base_pair_location'])); key=(c,p,y['effect_allele'].upper(),y['other_allele'].upper())
        for item,sign in queries.get(key,()):
            tag=(item['trait'],item['key'])
            by=sign*float(y['beta']); sy=float(y['standard_error']); pv=float(y['p_value'])
            if not all(map(math.isfinite,(by,sy,pv))) or sy<=0 or pv<0 or pv>1: raise SystemExit(f'Invalid CKB outcome effect at {tag}')
            matched[tag].append({'by':by,'sy':sy,'p':pv,'variant_id':y['variant_id']})
if scanned!=qc['rows']: raise SystemExit(f'Outcome row-count mismatch: {scanned} != {qc["rows"]}')
coverage={}; input_info={}; jobs=[]
for ti,trait in enumerate(traits):
    rows=[]
    for x in items_by_trait[trait]:
        hits=matched.get((trait,x['key']),[])
        if len(hits)>1: raise SystemExit(f'Duplicate exact CKB outcome rows for {trait} {x["key"]}')
        if len(hits)==1:
            y=hits[0]
            rows.append({'SNP':f'{x["chr"]}:{x["pos"]}:{x["ea"]}:{x["oa"]}',f'bx_{trait}':x['bx_trait'],'bx_ApoB':x['bx_ApoB'],'bx_Total_TG':x['bx_Total_TG'],f'sx_{trait}':x['sx_trait'],'sx_ApoB':x['sx_ApoB'],'sx_Total_TG':x['sx_Total_TG'],'by':y['by'],'sy':y['sy']})
    coverage[trait]={'candidate_tools':len(items_by_trait[trait]),'matched_exact_allele_pairs':len(rows),'unmatched':len(items_by_trait[trait])-len(rows)}
    if len(rows)<5: raise SystemExit(f'Insufficient matched variants for {trait}')
    inpath=outdir/'inputs'/f'{trait}_EstBB_to_CKB_I63.csv'
    if inpath.exists(): raise SystemExit(f'Input already exists: {inpath}')
    cols=['SNP',f'bx_{trait}','bx_ApoB','bx_Total_TG',f'sx_{trait}','sx_ApoB','sx_Total_TG','by','sy']
    with inpath.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); w.writerows(rows)
    input_hash=hashlib.md5(inpath.read_bytes()).hexdigest()
    input_info[trait]={'path':str(inpath),'rows':len(rows),'md5':input_hash,'sha256':hashlib.sha256(inpath.read_bytes()).hexdigest()}
    wslpath='/mnt/h/'+str(inpath).split(':\\',1)[1].replace('\\','/')
    for cut in (0.25,0.5,1.0):
        c=pcor_lookup[(trait,cut)]
        jobs.append({'job_id':f'CKB_I63_{trait}_EstBB_z{cut:g}','input_csv':wslpath,'pcor':c['pcor'],'pcor_traits':c['pcor_traits'],'covariance_label':c['covariance_label'],'ci_method':'jackknife'})
# Three balanced batches, one worker per three candidates (9 jobs each).
allconfig={'jobs':jobs}
(outdir/'jobs_all.json').write_text(json.dumps(allconfig,indent=2,ensure_ascii=False),encoding='utf-8')
for b in range(3):
    sel=jobs[b*9:(b+1)*9]
    (outdir/'batches'/f'batch_{b+1:02d}_jobs.json').write_text(json.dumps({'jobs':sel},indent=2,ensure_ascii=False),encoding='utf-8')
    (outdir/'batches'/f'batch_{b+1:02d}_results.json').unlink(missing_ok=True)
protocol={
 'analysis':'CKB I63 cross-ancestry outcome check using frozen nine candidates',
 'outcome':'CKB PheWeb I63 cerebral infarction; 14302 cases and 67954 controls per official phenotype page',
 'exposure':'EstBB NMR exposure GWAS; frozen Stage D joint tools for candidate, ApoB, total TG',
 'candidate_set':'fixed nine from prior primary analysis; no metabolome-wide rescreen',
 'instrument_selection':'existing Stage D selected tools retained unchanged; exact GRCh37 coordinate and unordered allele-pair matching to CKB; beta sign aligned to the EstBB exposure effect allele',
 'models':'Q-het MVMR v0.4.9, candidate + ApoB + total TG, using the previously frozen EstBB exposure-error correlation matrices at z cutoffs 0.25, 0.5, 1.0; jackknife intervals; exposure-outcome covariance assumed zero',
 'multiplicity':'primary pcor cutoff 0.5: Holm across the nine fixed candidates; other covariance cutoffs are sensitivity analyses only',
 'interpretation':'cross-ancestry outcome follow-up; does not establish ancestry-matched exposure replication; European LD clumping was retained from the source tool set, so EAS LD transport is not certified',
 'data_handling':'decrypted CKB summary statistics and matched rows remain local in this H-drive research directory; no key is stored; do not upload decrypted summary statistics or the key to GitHub or public services',
 'source_outcome_sha256':outcome_sha,'source_tool_sha256':source_hashes,'matched_inputs':input_info,'coverage':coverage,
 'frozen_matrices':len(jobs),'batch_count':3,'completed_utc':datetime.now(timezone.utc).isoformat()
}
(outdir/'protocol.json').write_text(json.dumps(protocol,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({'scanned_outcome_rows':scanned,'candidate_coverage':coverage,'models':len(jobs),'batch_jobs':[len(json.loads((outdir/'batches'/f'batch_{i:02d}_jobs.json').read_text(encoding='utf-8'))['jobs']) for i in range(1,4)],'protocol':str(outdir/'protocol.json')},indent=2,ensure_ascii=False))
