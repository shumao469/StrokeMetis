"""Audit working covariance sensitivity; no causal inference or matrix modification."""
import json, hashlib, os
from pathlib import Path
from datetime import datetime
from itertools import combinations
import numpy as np
base=Path(r'H:\卒中血液代谢\StrokeMetis_ApoA1_20261209')
out=base/'covariance_uncertainty_audit_20261209'
old=Path(r'H:\卒中血液代谢\机制深化_20261102\协方差受控恢复_20261105\analysis\all114_lambda_estimates.json')
new=base/'apoa1_42_estimates_30_matrices.json'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,obj):
    p=out/name; t=p.with_suffix(p.suffix+'.tmp')
    t.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8'); os.replace(t,p)
f=json.loads((base/'final_freeze.json').read_text(encoding='utf8'))
plan=json.loads((base/'protocol_apoa1.json').read_text(encoding='utf8'))
assert sha(new)==f['sha256'] and sha(old)==plan['original_114_sha256']
assert not (out/'freeze.json').exists()
protocol={'created':datetime.now().astimezone().isoformat(),'scope':'Descriptive covariance sensitivity audit only; no confidence intervals or MR estimates','source_new_sha256':sha(new),'source_old_sha256':sha(old),'thresholds':[0.25,0.5,1.0],'primary':0.5,'eligibility':'Original unprojected positive definite matrix and no boundary estimate','uncertainty':'Pairwise leave-one-chromosome-out ranges and threshold changes describe sensitivity; neither constitutes a CI. Matched chromosome omission matrices cannot be reconstructed from ranges.','retry':0,'original_frozen_inputs_changed':False}
save('protocol.json',protocol)
o=json.loads(old.read_text(encoding='utf8'))['rows']; n=json.loads(new.read_text(encoding='utf8')); rows=o+n['rows']
lookup={(r['cohort'],frozenset((r['trait1'],r['trait2'])),float(r['z_threshold'])):r for r in rows}
records=[]
for m in n['matrices']:
    co,tr,cut=m['cohort'],m['target'],m['cut']
    pairs=[]
    for a,b in combinations(m['traits'],2):
        r=lookup[(co,frozenset((a,b)),cut)]
        low,high=r.get('leave_chr_range',[r.get('leave_chr_out_min'),r.get('leave_chr_out_max')])
        pairs.append({'traits':[a,b],'lambda':r['lambda_est'],'leave_chr_range':[low,high],'range_crosses_zero':low<0<high})
    eig=float(np.linalg.eigvalsh(np.array(m['matrix'],dtype=float)).min())
    assert abs(eig-m['min_eigenvalue'])<1e-10
    records.append({'cohort':co,'target':tr,'threshold':cut,'minimum_eigenvalue':eig,'eligible':m['eligible'],'pairs':pairs})
summary={'created':datetime.now().astimezone().isoformat(),'matrix_count':len(records),'eligible_count':sum(x['eligible'] for x in records),'ineligible':[{'cohort':x['cohort'],'target':x['target'],'threshold':x['threshold'],'min_eigenvalue':x['minimum_eigenvalue']} for x in records if not x['eligible']],'primary_eligible_count':sum(x['eligible'] and x['threshold']==0.5 for x in records),'primary_matrix_count':sum(x['threshold']==0.5 for x in records),'records':records,'interpretation':'Descriptive sensitivity only; matched chromosome-level matrices and covariance-uncertainty propagation remain unavailable; original thresholds and multiplicity rules remain unchanged.'}
save('audit.json',summary)
save('freeze.json',{'created':datetime.now().astimezone().isoformat(),'protocol_sha256':sha(out/'protocol.json'),'audit_sha256':sha(out/'audit.json'),'state':'descriptive_audit_complete','causal_inference_admitted':False})
print('completed',len(records),'eligible',summary['eligible_count'],'primary',summary['primary_eligible_count'])
