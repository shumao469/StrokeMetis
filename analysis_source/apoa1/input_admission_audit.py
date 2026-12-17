import json, csv, hashlib
from pathlib import Path
from datetime import datetime

root=Path(r'H:\卒中血液代谢')
dst=root/'StrokeMetis_ApoA1_20261209'
base=root/'机制深化_20261102'
meta=json.loads((base/'audit'/'existing_inputs_audit.json').read_text(encoding='utf-8'))
lam=json.loads((base/'协方差受控恢复_20261105'/'analysis'/'all114_lambda_estimates.json').read_text(encoding='utf-8'))['rows']
traits=['HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct']
records={x['trait']:x for x in meta['traits'] if x['trait'] in traits+['ApoA1','ApoB','Total_TG']}
def info(p):
    return {'path':str(p),'exists':p.exists(),'bytes':p.stat().st_size if p.exists() else None}
def readtools(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f); cols=reader.fieldnames; rows=list(reader)
    return cols,rows
out={'created_local':datetime.now().astimezone().isoformat(),'scope':'Feasibility audit only; no inference; prior frozen inputs read only','source_gwas':{},'cohorts':{},'qualification':'Not admitted for four-exposure inference until full aligned union instrument clumping, outcome harmonisation and covariance uncertainty assessment','prior_family_unchanged':True}
for cohort in ('EstBB','UKBB'):
    acc=records['ApoA1']['accessions'][cohort]
    p=root/'全代谢GWAS系统筛选_20261008'/'full_GWAS'/f'{acc}.tsv.gz'
    fr=root/'全代谢GWAS系统筛选_20261008'/'freezes'/f'03_full_GWAS_{acc}.json'
    out['source_gwas'][cohort]={'accession':acc,**info(p),'prior_freeze':info(fr)}
    ap=root/'阶段AD自动执行_20261016'/'D'/'lipid'/acc/'joint_selected_tools.csv'
    ac,ar=readtools(ap); keys={r['key'] for r in ar}
    co={'apoa1_selected':len(keys),'apoa1_columns':ac,'targets':{}}
    for tr in traits:
        aid=records[tr]['accessions'][cohort]; tp=root/'阶段AD自动执行_20261016'/'D'/'lipid'/aid/'joint_selected_tools.csv'
        cols,rows=readtools(tp); ks={r['key'] for r in rows}; common=ks&keys
        tmap={r['key']:r for r in rows}; amap={r['key']:r for r in ar}
        same=swap=other=0
        for k in common:
            t,a=tmap[k],amap[k]; te=(t['effect_allele'],t['other_allele']); ae=(a['effect_allele'],a['other_allele'])
            if te==ae:same+=1
            elif te==ae[::-1]:swap+=1
            else:other+=1
        exposure=[tr,'ApoB','Total_TG','ApoA1']; missing=[]
        for i in range(len(exposure)):
            for j in range(i+1,len(exposure)):
                pair={exposure[i],exposure[j]}
                if not any(r['cohort']==cohort and {r['trait1'],r['trait2']}==pair and r['z_threshold']==0.5 for r in lam):missing.append(sorted(pair))
        co['targets'][tr]={'accession':aid,'path':str(tp),'selected':len(ks),'selected_key_overlap':len(common),'same_order_alleles':same,'reversed_alleles':swap,'other_alleles':other,'candidate_columns':cols,'missing_covariance_pairs_at_0_5':missing,'counts_are_preexisting_selection_overlap_not_harmonised_outcome':True}
    out['cohorts'][cohort]=co
p=dst/'input_admission_audit.json'; p.write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(out,ensure_ascii=False,indent=2))
