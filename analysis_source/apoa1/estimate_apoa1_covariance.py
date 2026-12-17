"""Exploratory, fixed-pair ApoA1 null-score sensitivity. Original inputs read-only."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import json, time, hashlib, traceback, importlib.util
from pathlib import Path
from datetime import datetime
import numpy as np
import pandas as pd

ROOT=Path('H:/卒中血液代谢/StrokeMetis_ApoA1_20261209')
BASE=Path('H:/卒中血液代谢/机制深化_20261102')
RECOVERY=BASE/'协方差受控恢复_20261105/code/align_covariance_variants.py'
META=BASE/'audit/existing_inputs_audit.json'
RAW=Path('H:/卒中血液代谢/全代谢GWAS系统筛选_20261008')
OLD=BASE/'协方差受控恢复_20261105/analysis/all114_lambda_estimates.json'
TRAITS=('ApoA1','ApoB','Total_TG','HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct')
TARGETS=TRAITS[3:]
PAIRS=tuple(tuple(sorted(('ApoA1',t))) for t in TRAITS[1:])
CUTS=(.25,.5,1.)
def hashfile(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(name, obj):
    p=ROOT/name; tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');os.replace(tmp,p)
def at():return datetime.now().astimezone().isoformat()
spec=importlib.util.spec_from_file_location('recovery',RECOVERY); rec=importlib.util.module_from_spec(spec);spec.loader.exec_module(rec)
legacy=rec.load_legacy()
def prepare():
    assert not (ROOT/'protocol_apoa1.json').exists()
    meta=json.loads(META.read_text(encoding='utf8')); traits={r['trait']:r for r in meta['traits']}
    sources=[]
    for co in ('EstBB','UKBB'):
        for tr in TRAITS:
            aid=traits[tr]['accessions'][co]; f=RAW/'freezes'/f'03_full_GWAS_{aid}.json';a=RAW/'exposure_instruments'/f'{aid}_full_scan_audit.json'
            m=json.loads(f.read_text(encoding='utf8')); q=json.loads(a.read_text(encoding='utf8'))
            assert m['verification_passed'] and m['verification']['passed'] and q['publisher_MD5_pass'] and q['gzip_CRC_to_EOF'] and q['rows_scanned']==legacy.EXPECTED_ROWS[co]
            r=[x for x in m['files'] if x['path'].endswith('.tsv.gz') and 'all_genomewide' not in x['path']]; assert len(r)==1; p=Path(r[0]['path']); assert r[0]['sha256']==q['sha256'] and p.stat().st_size==r[0]['bytes']
            sources.append({'cohort':co,'trait':tr,'accession':aid,'path':str(p),'fingerprint':legacy.fingerprint(p),'source_sha256_accepted':q['sha256'],'marker_sha256':hashfile(f),'marker':str(f)})
    plan={'at':at(),'pairs':PAIRS,'cuts':CUTS,'sources':sources,'legacy_script':str(legacy.__file__),'legacy_sha256':hashfile(legacy.__file__),'recovery_script':str(RECOVERY),'recovery_sha256':hashfile(RECOVERY),'worker_script_sha256':hashfile(__file__),'original_114_sha256':hashfile(OLD),'scope':'Exploratory working exposure-error correlations; unknown true covariance; no new causal independence claim','automatic_retries':0,'prior_multiplicity_and_freezes_unchanged':True,'chunk_rows':100000}
    save('protocol_apoa1.json',plan); save('status_apoa1.json',{'at':at(),'state':'prepared','completed_cohorts':0}); print('Prepared')
def run():
    plan=json.loads((ROOT/'protocol_apoa1.json').read_text(encoding='utf8'))
    assert hashfile(__file__)==plan['worker_script_sha256'] and hashfile(RECOVERY)==plan['recovery_sha256'] and hashfile(legacy.__file__)==plan['legacy_sha256'] and hashfile(OLD)==plan['original_114_sha256']
    assert not (ROOT/'worker_started_once.json').exists();save('worker_started_once.json',{'at':at(),'pid':os.getpid(),'automatic_retries':0})
    legacy.lower_own_resources(); allrows=[];start=time.monotonic(); old=json.loads(OLD.read_text(encoding='utf8'))['rows']
    for co in ('EstBB','UKBB'):
        src=[s for s in plan['sources'] if s['cohort']==co]; readers={}; stats={};n=0; last=0;audit={}
        for s in src:
            assert legacy.fingerprint(s['path'])==s['fingerprint'] and hashfile(s['marker'])==s['marker_sha256']
            readers[s['trait']]=pd.read_csv(s['path'],sep='\t',usecols=list(legacy.COLUMNS),chunksize=plan['chunk_rows'],compression='gzip',dtype={'chromosome':'int64','base_pair_location':'int64','effect_allele':str,'other_allele':str,'beta':'float64','standard_error':'float64','effect_allele_frequency':'float64','info':'float64'})
        try:
            for frames in rec.normalized_batches(readers,audit=audit):
                d,_=legacy.add_chunk(frames,PAIRS,CUTS,stats);n+=d
                if n-last>=1000000:
                    save('status_apoa1.json',{'at':at(),'state':'scanning','cohort':co,'rows_per_source':n,'expected':legacy.EXPECTED_ROWS[co],'elapsed_seconds':round(time.monotonic()-start,1),'pid':os.getpid(),'automatic_retries':0});last=n
        finally:
            for reader in readers.values():reader.close()
        assert n==legacy.EXPECTED_ROWS[co]
        for s in src:assert legacy.fingerprint(s['path'])==s['fingerprint']
        rows=[]
        for t1,t2 in PAIRS:
            for cut in CUTS:
                vs=np.array([stats.get((t1,t2,cut,ch),np.zeros(6))[:4] for ch in range(1,23)])
                tot=vs.sum(axis=0); e=legacy.estimate(*tot,cut,80); chk=legacy.estimate(*tot,cut,120)
                assert abs(e-chk)<1e-5
                loo=[legacy.estimate(*(tot-v),cut,80) for v in vs]
                rows.append({'cohort':co,'trait1':t1,'trait2':t2,'z_threshold':cut,'n_null':int(tot[0]),'lambda_est':e,'quadrature_check':chk,'leave_chr_range':[min(loo),max(loo)],'boundary':abs(e)>.99,'true_covariance_known':False})
        save(f'{co}_apoa1_lambda.json',{'rows':rows,'raw_rows_per_source':n,'alignment_audit':audit,'input_fingerprints_unchanged':True,'conditional_on_null_score_assumptions':True});allrows+=rows
        save(f'{co}_freeze.json',{'at':at(),'path':str(ROOT/f'{co}_apoa1_lambda.json'),'sha256':hashfile(ROOT/f'{co}_apoa1_lambda.json'),'rowcount':len(rows),'exact_key_and_eof_pass':True})
        save('status_apoa1.json',{'at':at(),'state':'cohort_completed','cohort':co,'elapsed_seconds':round(time.monotonic()-start,1),'pid':os.getpid()})
    matrices=[]; lookup={(r['cohort'],frozenset((r['trait1'],r['trait2'])),float(r['z_threshold'])):r for r in old+allrows}
    for co in ('EstBB','UKBB'):
        for tr in TARGETS:
            ts=[tr,'ApoB','Total_TG','ApoA1']
            for cut in CUTS:
                matrix=np.eye(4); entries=[]
                for i in range(4):
                    for j in range(i):
                        row=lookup[(co,frozenset((ts[i],ts[j])),cut)];matrix[i,j]=matrix[j,i]=row['lambda_est'];entries.append(row)
                ev=float(np.linalg.eigvalsh(matrix).min()); boundary=any(r['boundary'] for r in entries)
                matrices.append({'cohort':co,'target':tr,'cut':cut,'traits':ts,'matrix':matrix.tolist(),'min_eigenvalue':ev,'eligible':ev>1e-10 and not boundary,'true_covariance_known':False,'covariance_estimation_uncertainty_propagated':False})
    save('apoa1_42_estimates_30_matrices.json',{'rows':allrows,'matrices':matrices,'assumptions':'unpruned null variants, no exposure-outcome error covariance; exploratory only'})
    save('final_freeze.json',{'at':at(),'path':str(ROOT/'apoa1_42_estimates_30_matrices.json'),'sha256':hashfile(ROOT/'apoa1_42_estimates_30_matrices.json'),'estimates':len(allrows),'matrices':len(matrices),'eligible_matrices':sum(x['eligible'] for x in matrices)})
    save('status_apoa1.json',{'at':at(),'state':'complete','elapsed_seconds':round(time.monotonic()-start,1),'pid':os.getpid(),'freeze':'final_freeze.json'})
if __name__=='__main__':
    import sys
    try: {'prepare':prepare,'run':run}[sys.argv[1]]()
    except Exception as e:
        save('status_apoa1.json',{'at':at(),'state':'failed_no_retry','error':str(e),'traceback':traceback.format_exc(),'pid':os.getpid()});raise
