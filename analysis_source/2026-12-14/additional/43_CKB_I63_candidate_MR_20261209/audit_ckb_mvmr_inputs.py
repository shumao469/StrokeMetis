import csv,json
from pathlib import Path
import numpy as np
root=Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202\43_CKB_I63_candidate_MR_20261209")
config=json.loads((root/'jobs_all.json').read_text(encoding='utf-8'))
by_path={j['input_csv']:j for j in config['jobs']}
unique={}
for j in config['jobs']:
    unique[j['input_csv']]=j
rows=[]; errors=[]
for path,j in unique.items():
    p=Path(path.replace('/mnt/h/','H:/').replace('/','\\'))
    with p.open(newline='',encoding='utf-8-sig') as f:
        rd=csv.DictReader(f); data=list(rd); cols=rd.fieldnames
    bx=[c for c in cols if c.startswith('bx_')]; sx=[c.replace('bx_','sx_',1) for c in bx]
    x=np.array([[float(r[c]) for c in bx] for r in data]); s=np.array([[float(r[c]) for c in sx] for r in data]); y=np.array([float(r['by']) for r in data]); sy=np.array([float(r['sy']) for r in data])
    if x.shape[0]<=x.shape[1]+1: errors.append(f'insufficient rows: {path}')
    rank=int(np.linalg.matrix_rank(x)); cond=float(np.linalg.cond(x)); finite=bool(np.isfinite(x).all() and np.isfinite(s).all() and np.isfinite(y).all() and np.isfinite(sy).all() and (s>0).all() and (sy>0).all())
    if rank!=x.shape[1] or not finite: errors.append(f'rank/finite gate failed: {path}')
    rows.append({'input':path,'n':len(data),'k':x.shape[1],'rank':rank,'design_condition_number':cond,'finite_effects_and_positive_SE':finite})
for j in config['jobs']:
    pcor=np.array(j['pcor'],dtype=float)
    ev=np.linalg.eigvalsh(pcor)
    if pcor.shape!=(3,3) or not np.allclose(pcor,pcor.T,atol=1e-10) or not np.allclose(np.diag(pcor),1) or ev.min()<=1e-10: errors.append(f'pcor gate failed: {j["job_id"]}')
report={'jobs':len(config['jobs']),'unique_inputs':len(unique),'input_checks':rows,'errors':errors,'passed':not errors}
(root/'input_admission_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
if errors: raise SystemExit(2)
