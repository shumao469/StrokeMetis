import importlib.util,json,hashlib
from pathlib import Path
root=Path('H:/卒中血液代谢/StrokeMetis_ApoA1_20261209/mvmr_four_exposure_recovery_20261209')
spec=importlib.util.spec_from_file_location('recover_worker',root/'wait_and_run.py');w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
p=root/'preflight_fixture';p.mkdir(exist_ok=True)
w.PREP=p/'prep';w.CHR=p/'chr';w.PREP.mkdir(exist_ok=True);w.CHR.mkdir(exist_ok=True)
dump=lambda path,obj:path.write_text(json.dumps(obj),encoding='utf8')
entries=[]
for co in ('EstBB','UKBB'):
 for tr in w.traits:
  d=w.PREP/co/tr;d.mkdir(parents=True,exist_ok=True)
  out='GCST90104540' if co=='EstBB' else 'finngen_R7_I9_STR_EXH'
  file=d/(out+'_harmonised.csv');file.write_text('placeholder,synthetic\n1,2\n')
  dump(d/'freeze.json',{'verification_passed':True,'files':[{'path':str(file),'bytes':file.stat().st_size,'sha256':w.sha(file)}]})
  entries.append({'cohort':co,'trait':tr,'rank':4,'matched':10})
aud={'all_10_verified':True,'rows':entries};dump(w.PREP/'independent_prep_audit.json',aud)
plan={'outcomes':{'EstBB':'GCST90104540','UKBB':'finngen_R7_I9_STR_EXH'}}
assert len(w.verify_prep(plan))==10
aud['rows'][0]['rank']=3;dump(w.PREP/'independent_prep_audit.json',aud)
try:w.verify_prep(plan);raise RuntimeError('invalid rank was accepted')
except AssertionError:pass
aud['rows'][0]['rank']=4;aud['rows'][0]['matched']=5;dump(w.PREP/'independent_prep_audit.json',aud)
try:w.verify_prep(plan);raise RuntimeError('insufficient instruments were accepted')
except AssertionError:pass
(w.CHR/'protocol.json').write_text('{}');(w.CHR/'summary.json').write_text('{}')
cf={}
for co in ('EstBB','UKBB'):
 (w.CHR/(co+'_chromosome_fits.json')).write_text('{}');(w.CHR/(co+'_chromosome_statistics.json')).write_text('{}')
 f=w.CHR/(co+'_freeze.json')
 dump(f,{'eof_and_full_estimate_agreement':True,'fits_sha256':w.sha(w.CHR/(co+'_chromosome_fits.json')),'stats_sha256':w.sha(w.CHR/(co+'_chromosome_statistics.json'))})
 cf[co+'_freeze_sha256']=w.sha(f)
dump(w.CHR/'freeze.json',dict(state='chromosome_sensitivity_complete',summary_sha256=w.sha(w.CHR/'summary.json'),protocol_sha256=w.sha(w.CHR/'protocol.json'),**cf))
assert w.verify_chr()['state']=='chromosome_sensitivity_complete'
(w.CHR/'summary.json').write_text('tampered')
try:w.verify_chr();raise RuntimeError('changed chromosome summary was accepted')
except AssertionError:pass
out={'tests':['full union 10 frozen inputs accepted','rank <4 rejected','matched <=5 rejected','chromosome freeze hashes accepted','tampered chromosome summary rejected'],'synthetic_only':True,'worker_sha256':w.sha(root/'wait_and_run.py')}
dump(root/'gate_preflight.json',out)
print(json.dumps(out,ensure_ascii=False))
