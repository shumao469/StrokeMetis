import csv, json, math, hashlib, time
from pathlib import Path
from collections import defaultdict
from datetime import datetime, timezone
root=Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\44_CKB_ApoA1_four_exposure_20261209')
source=Path(r'H:\卒中血液代谢\StrokeMetis_ApoA1_20261209\four_exposure_full_union\EstBB')
outcome=Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202\42_CKB_I63_authorized_extract_20261209\i63.tsv')
traits=['HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct']
queries=defaultdict(list); samples={}; hashes={}; matches=defaultdict(list)
for trait in traits:
 p=source/trait/'joint_selected_tools.csv'; hashes[trait]=hashlib.sha256(p.read_bytes()).hexdigest(); samples[trait]=[]; seen=set()
 with p.open(newline='',encoding='utf-8-sig') as f:
  rd=csv.DictReader(f); required={'status','reference_pass','chr37','pos37','ea37','oa37'}|{f'{x}_{v}' for x in ['bx','sx'] for v in [trait,'ApoB','Total_TG','ApoA1']}
  if not required.issubset(rd.fieldnames): raise RuntimeError(f'schema missing {trait}: {required-set(rd.fieldnames)}')
  for a in rd:
   if a['status']!='selected' or a['reference_pass'].lower()!='true': continue
   c=str(int(float(a['chr37']))); pos=str(int(float(a['pos37']))); ea=a['ea37'].upper(); oa=a['oa37'].upper(); k=(c,pos,ea,oa)
   if k in seen: raise RuntimeError(f'duplicate exposure key {trait} {k}')
   if {ea,oa} in ({'A','T'},{'C','G'}): raise RuntimeError(f'palindromic selected variant {trait} {k}')
   seen.add(k); vals={col:float(a[col]) for col in required if col.startswith(('bx_','sx_'))}
   if not all(math.isfinite(v) for v in vals.values()) or any(v<=0 for n,v in vals.items() if n.startswith('sx_')): raise RuntimeError(f'invalid exposure {trait} {k}')
   item={'trait':trait,'key':k,'values':vals};samples[trait].append(item)
   queries[(c,pos,ea,oa)].append((item,1));queries[(c,pos,oa,ea)].append((item,-1))
started=time.time(); n=0
with outcome.open(newline='',encoding='utf-8-sig') as f:
 rd=csv.DictReader(f,delimiter='\t')
 for y in rd:
  n+=1; c=y['chromosome']; c=str(int(c)) if c.isdigit() else c; pos=str(int(y['base_pair_location'])); key=(c,pos,y['effect_allele'].upper(),y['other_allele'].upper())
  for item,sign in queries.get(key,[]):
   by=sign*float(y['beta']); sy=float(y['standard_error']);
   if not math.isfinite(by) or not math.isfinite(sy) or sy<=0:raise RuntimeError('invalid CKB statistics')
   matches[(item['trait'],item['key'])].append((by,sy))
if n!=8999500:raise RuntimeError('incomplete CKB scan')
(root/'inputs').mkdir(exist_ok=True); coverage={}
for trait in traits:
 out=[]
 for item in samples[trait]:
  hits=matches.get((trait,item['key']),[])
  if len(hits)>1:raise RuntimeError(f'duplicate matched outcome {trait} {item["key"]}')
  if hits:
   by,sy=hits[0]; r={'SNP':':'.join(item['key'])}; r.update(item['values']);r.update(by=by,sy=sy);out.append(r)
 if len(out)<6:raise RuntimeError(f'insufficient matched instruments {trait}')
 path=root/'inputs'/f'{trait}_matched_four.csv';cols=['SNP']+[f'bx_{v}' for v in [trait,'ApoB','Total_TG','ApoA1']]+[f'sx_{v}' for v in [trait,'ApoB','Total_TG','ApoA1']]+['by','sy']
 with path.open('w',newline='',encoding='utf8') as f:w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(out)
 coverage[trait]={'selected':len(samples[trait]),'matched':len(out),'missing':len(samples[trait])-len(out),'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
manifest={'at_utc':datetime.now(timezone.utc).isoformat(),'scan_rows':n,'seconds':time.time()-started,'source_tool_sha256':hashes,'coverage':coverage,'status':'match_complete_waiting_for_LD_and_covariance_admission','interpretation':'EstBB exposures, CKB I63 outcome; East Asian LD not yet certified; no causal replication claim'}
(root/'match_audit.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
