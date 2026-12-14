"""Synthetic integration checks only; never clinical or genetic evidence."""
import json, shutil
import numpy as np
import pandas as pd
import stage21_multisignal_regions as r

folder=r.CTRL/'tests/regional_preflight'
folder.mkdir(parents=True,exist_ok=True)
assert not (folder/'report.json').exists(), 'Preserve an existing test proof'
r.save(folder/'config.json',dict(windows_bp=r.WINDOWS,p12=r.P12,L=[10,20],ridge=[.02,.1]))
rng=np.random.default_rng(20261016)
G=rng.normal(size=(220,503))
LD=np.corrcoef(G)
keys=[f'1:{100000+i}:AC' for i in range(220)]
data=pd.DataFrame({'key':keys})
for t,scale in [('X',1),('ApoB',.9),('TG',.8),('Y',1.05)]:
 data['b_'+t]=.1*scale*LD[:,40]
 data['s_'+t]=.01
for window in r.WINDOWS:
 path=folder/f'w{window}';path.mkdir(exist_ok=True)
 data.to_csv(path/'aligned.csv',index=False)
 np.savetxt(path/'LD.csv',LD,delimiter=',')
 np.savetxt(path/'spot_genotypes.csv',G[:20],delimiter=',')
 np.savetxt(path/'spot_LD.csv',LD[:20,:20],delimiter=',')
 r.save(path/'coverage.json',dict(eligible_for_model=True,sample_size={t:8000 for t in ['X','ApoB','TG','Y']},full_lead_retained={t:True for t in ['X','ApoB','TG','Y']},anchor_retained=True))
 rows=[]
 for t in ['X','ApoB','TG']:
  for prior in r.P12:
   pp,_=r.coloc_abf(data['b_'+t],data['s_'+t],data.b_Y,data.s_Y,p12=prior)
   rows.append(dict(trait=t,p12=prior,**{f'PP{i}':float(p) for i,p in enumerate(pp)}))
 pd.DataFrame(rows).to_csv(path/'ABF_python.csv',index=False)
script=folder/'stage21_multisignal_regions.R';shutil.copy2(r.WORK/script.name,script)
r.rjob(folder,script,seconds=900)
audit=r.anchored_audit(folder)
assert audit['anchors']>=3 and audit['anchored_grid_rows']==36*audit['anchors'],audit
checks=pd.read_csv(folder/'independent_crosschecks.csv')
assert len(checks)==27 and checks.ABF_error.max()<1e-7 and checks.LD_error.max()<1e-8
qc=pd.read_csv(folder/'RSS_diagnostics.csv');assert len(qc)==12 and qc.diagnostic_gate_pass.all(),qc.to_dict('records')
assert r.unique_match({'members':['a']},[])[1]=='no_credible_set'
assert r.unique_match({'members':['a']},[{'members':['a']},{'members':['a']}])[1]=='ambiguous_CS_match'
empty=folder/'empty_case';empty.mkdir(exist_ok=True)
r.save(empty/'credible_sets.json',[])
pd.DataFrame(columns=['window','trait','L','ridge','p12','idx1','idx2','PP.H4.abf','inference_eligible']).to_csv(empty/'all_signal_pairs.csv',index=False)
assert r.anchored_audit(empty)['anchors']==0
r.save(folder/'report.json',dict(passed=True,synthetic_only=True,seed=20261016,independent_ABF_max_error=float(checks.ABF_error.max()),independent_LD_max_error=float(checks.LD_error.max()),RSS_checks=len(qc),**audit,no_CS_and_ambiguity_checks_passed=True))
print(json.dumps(json.loads((folder/'report.json').read_text(encoding='utf-8'))))
