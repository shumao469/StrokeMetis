"""Regional descriptive analysis under fixed protocol.json; Python 3.10+, no network or training."""
import os,sys,time,gzip,csv,hashlib,json,argparse,collections,math
from pathlib import Path
here=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
for k in ('TEMP','TMP','TMPDIR'):os.environ[k]=str(here)
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.special import log_ndtr,logsumexp
parent=here.parent/'76_particle_review_20261217'
reg=next(here.parent.glob('59_composition*/regional_nominal_qtl'))
centres={1:111195494,2:187377642,9:15304784,12:4275678,14:24402720,15:101528455,21:44851537}
def check(ok,msg):
    if not ok:raise ValueError(msg)
def stamp():return time.strftime('%Y-%m-%dT%H:%M:%S%z')
def load(p):return json.loads(Path(p).read_text('utf-8-sig'))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as fd:
        for b in iter(lambda:fd.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def save(p,obj):
    t=p.with_name('.'+p.name+'.tmp'+str(os.getpid()))
    t.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    os.replace(t,p)
def progress(out,stage,done,total,status='running',**kw):
    save(out/'progress.json',dict(stage=stage,status=status,updated=stamp(),completed=done,total=total,fraction=done/total,**kw))
def verify(out,status='complete_frozen'):
    f=load(out/'freeze.json')
    check(f['status']==status,'unexpected freeze status')
    for rel,expected in f['sha256'].items():
        check(sha(out/rel)==expected,'hash mismatch '+str(out/rel))
    if (out/'sources.json').exists():
        for p,s in load(out/'sources.json').items():check(sha(p)==s,'source changed '+p)
    return f
def read(p):
    with Path(p).open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    check(len(rows)>0,'empty output '+str(p))
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    check(len(read(p))==len(rows),'output count mismatch')
def key(c,x,a,b):return (int(c),int(x),*sorted([a,b]))
def vk(s):return key(*s.removeprefix('chr').split('_'))
def clean(k):return k[2] in ['A','C','G','T'] and k[3] in ['A','C','G','T'] and k[2]!=k[3] and k[2:] not in [('A','T'),('C','G')]
def orient(beta,ea,oa,eaf,alt):
    check(alt in (ea,oa) and ea!=oa,'allele')
    return (beta,eaf) if ea==alt else (-beta,1-eaf)
def valid(b,s,a,i):return all(math.isfinite(t) for t in [b,s,a,i]) and s>0 and .01<=a<=.99 and i>=.8
def abf(lab,b,se,sd):
    v=se*se
    prior=sd*sd
    weights=.5*(np.log(v/(v+prior))+(b/se)**2*prior/(v+prior))
    w=np.exp(weights-logsumexp(weights))
    # Independent normalized calculation using max-shifted odds.
    w2=np.sqrt(v/(v+prior))*np.exp(.5*(b/se)**2*(prior/(v+prior)) - np.max(.5*(b/se)**2*(prior/(v+prior))))
    check(np.allclose(w,w2/w2.sum(),rtol=1e-9,atol=1e-10) and abs(w.sum()-1)<1e-7,'ABF check '+lab)
    return w
def qtl_row(e):
    p=reg/Path(e['file']).name
    check(sha(p)==e['sha256'],'nominal QTL hash')
    d={};duplicates=set();allrows=read(p)
    check(len(allrows)==e['rows'],'QTL row count')
    for r in allrows:
        k=vk(r['variant'])
        if not clean(k) or abs(k[1]-centres[k[0]])>250000:continue
        check(k[:2]==(int(r['chromosome']),int(r['position'])) and r['molecular_trait_id']==e['gene_id'],'QTL key')
        b,s,a=map(float,[r['beta'],r['se'],r['maf']])
        if not valid(b,s,a,1):continue
        if k in d:duplicates.add(k)
        d[k]=(b,s,r['variant'].split('_')[-1],r['variant'])
    for k in duplicates:d.pop(k)
    return d
def index_gwas(gz,traits,allowed,nexp,out):
    d={tr:{} for tr in traits};dups={tr:set() for tr in traits};counts=collections.Counter()
    with gzip.open(gz,'rt',encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        check(reader.fieldnames==['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','info','rsid','trait'],'GWAS columns')
        for i,r in enumerate(reader,1):
            c=int(r['chromosome']);x=int(r['base_pair_location']);tr=r['trait']
            check(c in centres and abs(x-centres[c])<=250000 and tr in traits,'unexpected window/trait')
            counts[c,tr]+=1
            if i%200000==0:progress(out,'regional_input_check',i,nexp)
            ea,oa=r['effect_allele'],r['other_allele'];k=key(c,x,ea,oa)
            if k not in allowed:continue
            if k in d[tr]:dups[tr].add(k)
            try:b,s,a,info=map(float,[r['beta'],r['standard_error'],r['effect_allele_frequency'],r['info']])
            except ValueError:b=s=a=info=math.nan
            d[tr][k]=(b,s,a,info,ea,oa,r['rsid'])
    check(sum(counts.values())==nexp and len(counts)==len(centres)*len(traits),'window row/trait count')
    check(all(len({counts[c,tr] for tr in traits})==1 for c in centres),'trait count disagreement')
    for tr in traits:
        d[tr]={k:v for k,v in d[tr].items() if k not in dups[tr] and valid(*v[:4])}
    return d,{t:len(s) for t,s in dups.items()}
def compare(qtl,gwas,traits,anchor,meta):
    keys=sorted(set(qtl).intersection(*(gwas[t] for t in traits)))
    retained=[];dat=[]
    for k in keys:
        b,s,alt,vid=qtl[k];row=[(b,s)];freq=[]
        for t in traits:
            raw,se,eaf,info,ea,oa,rs=gwas[t][k]
            beta,af=orient(raw,ea,oa,eaf,alt)
            row.append((beta,se));freq.append(af)
        if max(freq)-min(freq)>.05:continue
        retained.append(k);dat.append(row)
    gate={**meta,'n_qtl_eligible':len(qtl),'n_pre_frequency':len(keys),'n_common':len(retained),'anchor_retained':anchor in retained,'common_fraction':len(retained)/len(qtl) if qtl else None}
    gate['status']='eligible' if 200<=len(retained)<10000 and anchor in retained else 'anchor_or_coverage'
    if gate['status']!='eligible':return gate,[],[]
    ix=retained.index(anchor);a=np.asarray(dat,dtype=float);check(np.all(np.isfinite(a)),'nonfinite')
    effects=[];sens=[]
    for j,lab in enumerate(['gene']+traits):
        b,se=a[ix,j,:]
        z=b/se;logp=-(math.log(2)+log_ndtr(-abs(z)))/math.log(10)
        effects.append(dict(**meta,measure=lab,beta_per_GTEx_alt=b,se=se,z=z,neglog10p_normal=logp,rank_abs_z=int(1+(np.abs(a[:,j,0]/a[:,j,1])>abs(z)).sum()),rsid=gwas[lab][anchor][-1] if j else ''))
    for sd in [.15,.05,.30]:
        gene=abf('gene',a[:,0,0],a[:,0,1],sd)
        for j,lab in enumerate(traits,1):
            w=abf(lab,a[:,j,0],a[:,j,1],sd)
            sens.append(dict(**meta,measure=lab,prior_sd=sd,n_common=len(retained),GTEx_anchor_weight=gene[ix],GWAS_anchor_weight=w[ix],profile_dot=gene@w,profile_minimum_sum=np.minimum(gene,w).sum(),GTEx_top=qtl[retained[gene.argmax()]][-1],GWAS_top=qtl[retained[w.argmax()]][-1]))
    return gate,effects,sens
def run(co,out):
    verify(here)
    srcs=[here/'freeze.json',here/'protocol.json',here/'previous_overlap_audit.csv',Path(__file__).resolve(),reg/'freeze.json',parent/'protocol.json',parent/'preflight_freeze.json',parent/f'{co}_freeze.json']
    f=load(parent/f'{co}_freeze.json')
    check(f['status']=='verified' and f['raw_sha256_matches']==16,'GWAS freeze')
    check(sha(parent/'protocol.json')==load(parent/'preflight_freeze.json')['sha256'],'parent preflight')
    for k,v in f['sha256'].items():
        check(sha(parent/k)==v,'upstream changed '+k);srcs.append(parent/k)
    gz=parent/'qtl'/f'{co}.tsv.gz'
    check(gz in srcs,'missing GWAS windows hash')
    a=load(parent/f'{co}_audit.json')
    check(a['cohort']==co and a['raw_sha256_matches']==16 and {int(k):v for k,v in a['windows'].items()}==centres,'coordinate/source gate')
    cfg=load(parent/'protocol.json')['old'];particle=cfg['candidate_particle_map'];trs=cfg['traits']
    efiles={};allowed=set()
    for e in load(reg/'freeze.json')['regions']:
        efiles[e['tissue'],e['gene_id']]=qtl_row(e);allowed.update(efiles[e['tissue'],e['gene_id']]);srcs.append(reg/Path(e['file']).name)
    check(len(efiles)==11 and len(trs)==16,'inputs')
    progress(out,'regional_input_check',0,a['window_rows'])
    gwas,dups=index_gwas(gz,trs,allowed,a['window_rows'],out)
    gates=[];effects=[];sens=[];excluded=[]
    m=[r for r in read(here/'previous_overlap_audit.csv') if float(r['pip'])>=.5]
    check(len(m)==55,'baseline count')
    for i,row in enumerate(m,1):
        t=row['trait'];k=vk(row['variant']);meta={x:row[x] for x in ['trait','variant','gene','tissue','pip']}
        meta.update(cohort=co)
        if t not in particle or row['target_own_GWS_QC']!='True':
            excluded.append(dict(**meta,reason='ratio_no_particle' if t not in particle else 'not_target_specific_EstBB_GWS_QC'))
            continue
        progress(out,'profile_comparison',i,len(m))
        qtl=efiles[row['tissue'],row['gene']]
        q,e,s=compare(qtl,gwas,[t,'ApoB','Total_TG',particle[t]],k,meta)
        gates.append(q);effects.extend(e);sens.extend(s)
    write(out/'excluded_legacy_records.csv',excluded);write(out/'eligibility.csv',gates)
    n=sum(r['status']=='eligible' for r in gates)
    check(len(gates)==11 and len(excluded)==44 and len(effects)==n*5 and len(sens)==n*12,'coverage reconciliation')
    if n:
        write(out/'anchor_effects.csv',effects);write(out/'regional_weights.csv',sens)
    check(all(0<=float(z['profile_dot'])<=1+1e-8 and 0<=float(z['profile_minimum_sum'])<=1+1e-8 for z in sens),'weights')
    summary=dict(cohort=co,legacy_records=55,eligible_for_screening=len(gates),eligible_after_harmonisation=n,distinct_eligible_variant_ids=sorted({z['variant'] for z in effects}),duplicate_ambiguous_keys_omitted_by_trait=dups,scope='Descriptive comparison of normalized within-window single-variant ABF profiles conditional on selected locus and shared variant mask. A profile score is neither a posterior for colocalisation nor evidence of burden independence. P values here use a normal approximation to beta/SE. Effect orientation uses GTEx ALT as the allele label. No participant-level or stroke-outcome linkage.')
    save(out/'summary.json',summary);save(out/'sources.json',{str(p):sha(p) for p in srcs})
    artifacts=[p for p in out.iterdir() if p.name not in ['freeze.json','progress.json']]
    save(out/'freeze.json',dict(status='complete_frozen',timestamp=stamp(),cohort=co,sha256={p.name:sha(p) for p in artifacts},summary=summary))
    verify(out)
    progress(out,'regional_profile_review',len(gates),len(gates),'complete_frozen',eligible=n)
    print(summary)
def selftest():
    check(orient(-1.,'A','G',.25,'G')==(1.,.75),'allele flip')
    check(orient(1.,'G','A',.5,'G')==(1.,.5),'allele keep')
    check(not clean(vk('chr1_1_A_T')) and not clean(vk('chr1_1_C_G')) and clean(vk('chr1_1_G_T')),'ambiguous')
    check(vk('chr1_1_G_T')!=vk('chr1_1_G_A') and vk('chr1_1_G_T')==vk('chr1_1_T_G'),'multiallelic')
    check(not valid(.1,0,.1,.9) and not valid(.1,.1,.009,.9) and not valid(.1,.1,.1,.79),'QC')
    q={key(1,i,'A','C'):(.8 if i==42 else .05,.1,'C',f'chr1_{i}_A_C') for i in range(201)}
    names=['X','ApoB','Total_TG','P']
    g={t:{k:(-v[0],v[1],.4,.95,'A','C','rs0') for k,v in q.items()} for t in names}
    g['P'][key(1,43,'A','C')]=(.01,.1,.1,.95,'A','C','rs0')
    a=key(1,42,'A','C');gate,e,s=compare(q,g,names,a,{})
    check(gate['status']=='eligible' and gate['n_common']==200 and abs(e[1]['beta_per_GTEx_alt']-.8)<1e-8 and len(s)==12 and all(z['GTEx_top']=='chr1_42_A_C' and z['profile_minimum_sum']>.999999 for z in s),'positive and frequency QC')
    without=q.copy();without.pop(a)
    check(compare(without,g,names,a,{})[0]['status']=='anchor_or_coverage','absent anchor')
    without=q.copy();without.pop(key(1,3,'A','C'))
    check(compare(without,g,names,a,{})[0]['status']=='anchor_or_coverage','199 rows')
    print('PASS synthetic orientation, multi-allelic, frequency, mask, n=199/200, anchor, ABF normalization')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cohort',choices=['EstBB','UKBB']);p.add_argument('--verify',action='store_true');p.add_argument('--test',action='store_true');args=p.parse_args()
    if args.test:selftest();sys.exit(0)
    if not args.cohort:p.error('--cohort required')
    output=here/('regional_'+args.cohort)
    if args.verify:
        f=verify(output);print(f['status'],args.cohort);sys.exit(0)
    check((parent/(args.cohort+'_freeze.json')).is_file(),'upstream not frozen')
    output.mkdir(exist_ok=False)
    try:run(args.cohort,output)
    except BaseException as exc:
        progress(output,'regional_gate',0,1,'stopped',reason=str(exc));raise

