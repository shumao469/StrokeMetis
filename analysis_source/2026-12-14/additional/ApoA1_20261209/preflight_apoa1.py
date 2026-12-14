import importlib.util,json,time
from pathlib import Path
import pandas as pd
root=Path('H:/卒中血液代谢/StrokeMetis_ApoA1_20261209')
spec=importlib.util.spec_from_file_location('worker',root/'estimate_apoa1_covariance.py');w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
plan=json.loads((root/'protocol_apoa1.json').read_text(encoding='utf8'));res=[]
for co in ('EstBB','UKBB'):
    start=time.monotonic();readers={};stats={};audit={}
    for s in [x for x in plan['sources'] if x['cohort']==co]:
        readers[s['trait']]=pd.read_csv(s['path'],sep='\t',usecols=list(w.legacy.COLUMNS),chunksize=100000,compression='gzip',dtype={'chromosome':'int64','base_pair_location':'int64','effect_allele':str,'other_allele':str,'beta':'float64','standard_error':'float64','effect_allele_frequency':'float64','info':'float64'})
    try:
        frames=next(w.rec.normalized_batches(readers,audit=audit));n,passed=w.legacy.add_chunk(frames,w.PAIRS,w.CUTS,stats)
        res.append({'cohort':co,'aligned_rows':n,'common_qc':passed,'statistics_cells':len(stats),'elapsed_s':round(time.monotonic()-start,2),'status':'prefix_pass'})
    finally:
        for x in readers.values():x.close()
(root/'preflight_prefix.json').write_text(json.dumps({'rows':res,'does_not_certify_full_file':True},indent=2),encoding='utf8');print(json.dumps(res,indent=2))
