import csv,json,math,statistics,hashlib
from collections import defaultdict
from pathlib import Path
from datetime import datetime,timezone
base=Path(r'H:\卒中血液代谢\StrokeMetis_Contrast_20261202')
out=base/'44_CKB_EAS_LD_audit_20261209'
source=Path(r'H:\卒中血液代谢\阶段AD自动执行_20261016\D\lipid')
inputs=base/'43_CKB_I63_candidate_MR_20261209'/'inputs'
trait_acc={'ApoB_by_ApoA1':'GCST90449369','HDL_C':'GCST90449383','L_VLDL_FC_pct':'GCST90449444','M_HDL_CE':'GCST90449453','M_HDL_C':'GCST90449455','M_HDL_L':'GCST90449458','S_HDL_PL_pct':'GCST90449513','S_VLDL_CE_pct':'GCST90449531','XS_VLDL_FC_pct':'GCST90449592'}
queries=defaultdict(list); rows=defaultdict(list)
for trait,acc in trait_acc.items():
 with (inputs/f'{trait}_EstBB_to_CKB_I63.csv').open(encoding='utf-8-sig',newline='') as f: matched={r['SNP'] for r in csv.DictReader(f)}
 with (source/acc/'joint_selected_tools.csv').open(encoding='utf-8-sig',newline='') as f:
  for r in csv.DictReader(f):
   if r['status']!='selected' or r['reference_pass'].lower()!='true':continue
   chrom=str(int(float(r['chr37'])));pos=str(int(float(r['pos37'])));ea=r['ea37'].upper();oa=r['oa37'].upper(); key=':'.join((chrom,pos,ea,oa))
   d={'trait':trait,'key':key,'matched':key in matched,'coordinate':(chrom,pos),'alleles':(ea,oa),'z_trait':float(r[f'bx_{trait}'])/float(r[f'sx_{trait}']),'outcome_rows_same_coordinate':0,'outcome_rows_same_alleles':0}
   rows[trait].append(d);queries[(chrom,pos)].append(d)
 assert len(matched)==sum(r['matched'] for r in rows[trait])
count=0
with (base/'42_CKB_I63_authorized_extract_20261209'/'i63.tsv').open(encoding='utf-8-sig',newline='') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  count+=1;c=r['chromosome'];c=str(int(c)) if c.isdigit() else c;p=str(int(r['base_pair_location']))
  for d in queries.get((c,p),()):
   d['outcome_rows_same_coordinate']+=1
   if sorted(d['alleles'])==sorted((r['effect_allele'].upper(),r['other_allele'].upper())):d['outcome_rows_same_alleles']+=1
assert count==8999500
summ=[];variants=[]
for trait,items in rows.items():
 for d in items:
  if d['matched'] and d['outcome_rows_same_alleles']!=1:raise ValueError('unexpected matched key '+d['key'])
  d['reason']='matched' if d['matched'] else ('coordinate_absent' if d['outcome_rows_same_coordinate']==0 else 'allele_pair_not_matched')
  variants.append({'trait':trait,'SNP':d['key'],'match_status':d['reason'],'exposure_z':d['z_trait'],'outcome_records_at_coordinate':d['outcome_rows_same_coordinate']})
 m=[d for d in items if d['matched']];u=[d for d in items if not d['matched']]
 ss=lambda a:sum(x['z_trait']**2 for x in a)
 summ.append({'trait':trait,'original_n':len(items),'matched_n':len(m),'unmatched_n':len(u),'match_fraction':len(m)/len(items),'unmatched_coordinate_absent':sum(x['reason']=='coordinate_absent' for x in u),'unmatched_allele_pair':sum(x['reason']=='allele_pair_not_matched' for x in u),'matched_median_abs_exposure_z':statistics.median(abs(x['z_trait']) for x in m),'unmatched_median_abs_exposure_z':statistics.median(abs(x['z_trait']) for x in u) if u else None,'matched_exposure_z2_fraction':ss(m)/ss(items)})
for name,data in [('tool_match_detail.csv',variants),('tool_match_summary.csv',summ)]:
 with (out/name).open('w',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
report={'time_utc':datetime.now(timezone.utc).isoformat(),'status':'completed_frozen','rows_scanned':count,'candidates':len(rows),'notes':'Exposure |Z| and sum(Z^2) are descriptive instruments-only measures, not variance explained or outcome power. Unmatched outcome effects are unknown; these summaries cannot quantify effect-estimate bias.','summary':summ}
(out/'tool_match_audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(report,indent=2,ensure_ascii=False),flush=True)
