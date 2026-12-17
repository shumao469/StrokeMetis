"""Descriptive projection audit. One frozen exposure cohort per invocation."""
import os,csv,json,math,sys,hashlib,argparse,traceback
from datetime import datetime
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parent
SRC=ROOT.parent/'76_particle_review_20261217'
for var in ('TEMP','TMP','TMPDIR'):os.environ[var]=str(ROOT)
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[var]='1'
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
CO={'EstBB':26173594,'UKBB':95729866}
N={'HDL_C':156,'L_VLDL_FC_pct':78,'M_HDL_CE':133,'M_HDL_C':133,'M_HDL_L':120,'S_HDL_PL_pct':101,'S_VLDL_CE_pct':98,'XS_VLDL_FC_pct':85}
MAP=dict(zip(N,['HDL_P','L_VLDL_P','M_HDL_P','M_HDL_P','M_HDL_P','S_HDL_P','S_VLDL_P','XS_VLDL_P']))
W=('equal','target_iv')
PIN='4c292ae8d967232681aadc100ae5d28ef2e281d3ab190cec2cd38948b095a033'
def now():return datetime.now().astimezone().isoformat(timespec='seconds')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def save(p,d):
    tmp=p.with_suffix('.tmp')
    with tmp.open('x',encoding='utf8') as f:json.dump(d,f,allow_nan=False,indent=2)
    assert not p.exists()
    tmp.rename(p)
def tab(p,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with p.open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    with p.open(encoding='utf8') as f:
        assert list(csv.DictReader(f,delimiter='\t'))==[{k:str(row.get(k,'')) for k in fields} for row in rows]
def key(r):return int(r['chromosome']),int(r['base_pair_location']),r['effect_allele'],r['other_allele']
def refs():
    p=read(SRC/'protocol.json')
    pre=read(SRC/'preflight_freeze.json')
    assert pre['passed'] is True and sha(SRC/'protocol.json')==pre['sha256']==PIN
    assert p['old']['candidate_particle_map']==MAP
    for name in ('particle17.py',r'backup\particle_load_attribution_worker.py'):
        assert sha(SRC/name)==p['locked'][name]
    result={}
    for t,n in N.items():
        q=p['old']['candidate_instrument_sets'][t]
        path=Path(q['path'])
        assert sha(path)==p['locked'][str(path)]
        with path.open(encoding='utf-8-sig') as f:r=[v for v in csv.DictReader(f) if v['status']=='selected']
        assert n==q['n']==len(r)==len(set(map(key,r)))==len({a['rsid'] for a in r})
        assert len({(ch,pos,tuple(sorted([a,b]))) for ch,pos,a,b in map(key,r)})==n
        result[t]=r
    return result
def frozen(co):
    path=SRC/(co+'_freeze.json')
    fr=read(path)
    assert fr['status']=='verified' and fr['raw_sha256_matches']==16 and fr['rows']==CO[co]
    assert set(fr['sha256'])=={f'{co}_audit.json',f'{co}_stats.json',f'{co}_lambda.json',f'{co}_selected.tsv',f'qtl/{co}.tsv.gz'}
    for fn,h in fr['sha256'].items():assert sha(SRC/fn)==h,fn
    audit=read(SRC/f'{co}_audit.json')
    assert audit['raw_sha256_matches']==16 and audit['cohort']==co and audit['rows']==audit['audit']['processed_rows_per_source']==CO[co]
    return {'freeze_sha256':sha(path),'sha256':fr['sha256']}
def obsindex(rows):
    d={}
    for r in rows:
        k=key(r)
        block=d.setdefault(k,{})
        assert r['trait'] not in block,'duplicated key and trait'
        block[r['trait']]=r
    expected=set(N)|set(MAP.values())|{'ApoB','Total_TG'}
    assert d and all(set(b)==expected for b in d.values())
    return d
def match(co,trait,r,obs):
    c,p,a,b=key(r)
    out=dict(trait=trait,particle=MAP[trait],chromosome=c,pos=p,ea=a,oa=b,rsid=r['rsid'],ref_alias=int(r['ref_rsid']!=r['rsid']))
    def drop(reason):return dict(out,status=reason),None
    if not 1<=c<=22 or p<1 or len({a,b})!=2 or not {a,b}<set('ACGT') or {a,b} in [{'A','T'},{'C','G'}]:return drop('invalid_or_palindromic')
    if r['reference_pass']!='True' or r['strand38to37'] not in ('+','-'):return drop('strand')
    lifted=(a+b) if r['strand38to37']=='+' else (a+b).translate(str.maketrans('ACGT','TGCA'))
    if r['ea37']+r['oa37']!=lifted or {r['a1'],r['a2']}!=set(lifted):return drop('reference_alleles')
    hits=[(obs[k],s) for k,s in [((c,p,a,b),1),((c,p,b,a),-1)] if k in obs]
    if not hits:return drop('key_absent')
    if len(hits)>1:return drop('ambiguous_key')
    block,s=hits[0]
    cols=[block[t] for t in [trait,'ApoB','Total_TG',MAP[trait]]]
    out.update(sign=s,gw_alias=int(any(v['rsid']!=r['rsid'] for v in cols)))
    x,se,af,info=np.array([[float(v[z]) for z in ('beta','se','eaf','info')] for v in cols]).T
    if np.any(se<=0) or not np.isfinite([x,se,af,info]).all() or not np.isfinite(x/se).all():return drop('invalid_value')
    x=x*s
    if s==-1:af=1-af
    orig=float(r['effect_allele_frequency'])
    assert math.isfinite(orig) and 0<orig<1
    delta=float(max(abs(af-orig)))
    out.update(eaf_spread=float(np.ptp(af)),max_abs_eaf_delta=delta,min_info=float(min(info)))
    if co=='EstBB':
        np.testing.assert_allclose([x[0],se[0],af[0]],[float(r['beta']),float(r['standard_error']),orig],atol=1e-11,rtol=1e-7)
    if np.any(info<.8):return drop('info')
    if np.any((af<.01)|(af>.99)):return drop('maf')
    if np.ptp(af)>.01+1e-12:return drop('within_eaf')
    if delta>.1+1e-12:return drop('reference_eaf')
    return dict(out,status='kept'),[c,*x,se[0]]
def geometry(rows,mode):
    n=len(rows)
    if n<=5:return dict(n=n,status='insufficient_rows')
    m=np.array(rows,dtype=float)
    x=m[:,1:5].copy()
    if mode=='target_iv':x/=m[:,5,None]
    assert np.isfinite(x).all()
    if np.linalg.matrix_rank(x)<4:return dict(n=n,status='rank_deficient')
    y=x[:,0]
    z=x[:,1:3]
    full=x[:,1:]
    u=y-z@np.linalg.lstsq(z,y,rcond=None)[0]
    v=y-full@np.linalg.lstsq(full,y,rcond=None)[0]
    a,b=float(u@u),float(v@v)
    f=b/a
    q=np.linalg.qr(z,mode='reduced')[0]
    yt,pt=x[:,[0,3]].T
    yt=yt-q@(q.T@yt)
    pt=pt-q@(q.T@pt)
    crosscheck=float(1-(yt@pt)**2/((yt@yt)*(pt@pt)))
    assert abs(f-crosscheck)<1e-9 and 0<f<=1+1e-10 and 0<b<=a*(1+1e-10) and a<=(y@y)*(1+1e-10)
    sh=v*v/b
    return dict(n=n,status='computed',ss_initial=float(y@y),ss_apob_tg=a,ss_plus_particle=b,
        before_fraction=float(a/(y@y)),after_fraction=float(b/(y@y)),retained_fraction=f,partial_r2=1-f,
        top_snp_share=float(sh.max()),inverse_concentration=float(1/(sh@sh)),crosscheck_delta=abs(f-crosscheck))
def analyse(co,selection,obs):
    qc=[];allsets=[];loco=[]
    for tr,rr in selection.items():
        rows=[]
        for r in rr:
            record,v=match(co,tr,r,obs)
            qc.append(dict(cohort=co,**record))
            if v is not None:rows.append(v)
        for mode in W:
            info=dict(cohort=co,trait=tr,particle=MAP[tr],weights=mode,n_selected=len(rr))
            full=dict(**info,**geometry(rows,mode))
            tests=[dict(**info,omitted_chr=c,**geometry([v for v in rows if v[0]!=c],mode)) for c in sorted(set(x[0] for x in rows))]
            loco.extend(tests)
            valid=[(d['retained_fraction'],d['omitted_chr']) for d in tests if d['status']=='computed']
            full.update(n_chr=len(tests),n_omitted_computed=len(valid))
            if valid:
                full.update(loco_min=min(valid)[0],chr_at_min=min(valid)[1],loco_max=max(valid)[0],chr_at_max=max(valid)[1])
            allsets.append(full)
    return qc,allsets,loco
def locks():
    return {s:sha(ROOT/s) for s in ('geometry.py','protocol.md','synthetic.json')}
def test():
    assert not (ROOT/'preflight.json').exists()
    # Check locked selection metadata only. Synthetic tests do not read observed cohort exports.
    sel=refs()
    assert sum(map(len,sel.values()))==904
    assert all(match('UKBB',t,r,{})[0]['status']=='key_absent' for t,rows in sel.items() for r in rows)
    # Orthogonal components give before SSE 25 and after SSE 9.
    m=np.eye(8)
    y=2*m[0]-m[1]+4*m[2]+3*m[3]
    A=np.column_stack((np.arange(1,9),y,m[0],m[1],m[2],np.ones(8)))
    for mode in W:
        assert abs(geometry(A,mode)['retained_fraction']-.36)<1e-12
        assert geometry(A[:5],mode)['status']=='insufficient_rows'
        assert geometry(A[1:],mode)['status']=='rank_deficient'
    rr=[];generated=[]
    rng=np.random.default_rng(530)
    traits=sorted(set(MAP)|set(MAP.values())|{'ApoB','Total_TG'})
    for i in range(30):
        r=dict(chromosome=1+i%10,base_pair_location=i+11,effect_allele='G',other_allele='T',rsid=f'rs{i}',ref_rsid=f'rs{i}',reference_pass='True',strand38to37='+',ea37='G',oa37='T',a1='T',a2='G',effect_allele_frequency=.3,beta=rng.normal(),standard_error=rng.uniform(.01,.03))
        rr.append(r)
        for t in traits:
            z=dict(r,trait=t,beta=r['beta'] if t=='HDL_C' else rng.normal(),se=r['standard_error'],info=.95,eaf=.3)
            if i%2:z.update(effect_allele='T',other_allele='G',beta=-z['beta'],eaf=.7)
            generated.append(z)
    obs=obsindex(generated)
    qc,s,l=analyse('EstBB',{'HDL_C':rr},obs)
    assert len(qc)==30 and sum(v['sign']==-1 for v in qc)==15 and all(v['status']=='kept' for v in qc)
    assert len(s)==2 and len(l)==20 and all(v['status']=='computed' and v['n']==27 for v in l)
    qc,u,ll=analyse('UKBB',{tr:rr for tr in MAP},obs)
    assert len(qc)==240 and len(u)==16 and len(ll)==160 and all(d['status']=='computed' for d in u+ll)
    for bad in [generated[1:],generated+[generated[1]]]:
        try:obsindex(bad)
        except AssertionError:continue
        raise AssertionError('invalid key index accepted')
    r=rr[0]
    k=key(r)
    def check(r,d,reason):
        assert match('UKBB','HDL_C',r,d)[0]['status']==reason,reason
    check(dict(r,other_allele='C'),obs,'invalid_or_palindromic')
    check(dict(r,effect_allele='C',other_allele='A',ea37='C',oa37='A',a1='A',a2='C'),obs,'key_absent')
    check(dict(r,strand38to37='-'),obs,'reference_alleles')
    check(r,{**obs,(*k[:2],'T','G'):obs[k]},'ambiguous_key')
    for trait in ['HDL_C','ApoB','Total_TG','HDL_P']:
        for name,val,reason in [('eaf',.32,'within_eaf'),('se',0,'invalid_value'),('info',.79,'info'),('beta',float('nan'),'invalid_value'),('eaf',.003,'maf')]:
            check(r,{k:{**obs[k],trait:{**obs[k][trait],name:val}}},reason)
    check(dict(r,effect_allele_frequency=.5),obs,'reference_eaf')
    save(ROOT/'synthetic.json',dict(status='passed',time=now(),stage76_selection_metadata_rows=904,
        toy_retained_fraction=.36,synthetic_full_models=16,synthetic_omission_models=160,qc_controls_passed=True,
        read_stage76_cohort_exports=False,numpy=np.__version__,python=sys.version))
    h=locks()
    save(ROOT/'preflight.json',dict(status='passed',passed=True,time=now(),sha256=h,code_sha256=h['geometry.py'],
         geometry_sha256=h['geometry.py'],protocol_sha256=h['protocol.md'],stage76_protocol_sha256=PIN,
         production_launched=False,automatic_retries=0))
    print('synthetic checks passed',h)
def verify():
    pre=read(ROOT/'preflight.json')
    assert pre['status']=='passed' and pre['passed'] is True and pre['sha256']==locks() and pre['stage76_protocol_sha256']==PIN
    return sha(ROOT/'preflight.json')
def run(co):
    pre=verify()
    out=ROOT/co
    out.mkdir(exist_ok=False)
    try:
        ins=frozen(co)
        sel=refs()
        with (SRC/f'{co}_selected.tsv').open(encoding='utf-8-sig') as f:obs=obsindex(csv.DictReader(f,delimiter='\t'))
        qc,s,l=analyse(co,sel,obs)
        assert len(qc)==904 and len(s)==16
        assert len({(a['trait'],a['weights']) for a in s})==16
        for row in s:
            good=[a for a in qc if a['trait']==row['trait'] and a['status']=='kept']
            assert len(good)==row['n']
            leave=[a for a in l if a['trait']==row['trait'] and a['weights']==row['weights']]
            nums=Counter(a['chromosome'] for a in good)
            assert len(leave)==len(nums) and set(nums)=={a['omitted_chr'] for a in leave}
            assert all(r['n']==len(good)-nums[r['omitted_chr']] for r in leave)
        base=[v for v in s if v['weights']=='equal']
        status=dict(cohort=co,selected=904,kept=sum(v['n'] for v in base),qc_status=dict(Counter(d['status'] for d in qc)),
                    models=len(s),computed=sum(v['status']=='computed' for v in s),omission_models=len(l),
                    omission_computed=sum(v['status']=='computed' for v in l),
                    max_crosscheck_error=max((v['crosscheck_delta'] for v in s+l if v['status']=='computed'),default=None),
                    primary=base,outcome_accessed=False,strength_certified=False,gate76_unchanged=True)
        assert status['kept']==status['qc_status'].get('kept',0)
        tab(out/'alignment.tsv',qc)
        tab(out/'geometry.tsv',s)
        tab(out/'leave_chr_out.tsv',l)
        save(out/'summary.json',status)
        save(out/'inputs.json',dict(stage76=ins,stage76_protocol_sha256=PIN,preflight_sha256=pre,locked=locks()))
        assert read(out/'summary.json')==status and verify()==pre and frozen(co)==ins and refs()==sel
        hashes={n:sha(out/n) for n in ['alignment.tsv','geometry.tsv','leave_chr_out.tsv','summary.json','inputs.json']}
        assert all(h==sha(out/k) for k,h in hashes.items())
        save(out/'freeze.json',dict(status='complete_frozen',time=now(),cohort=co,sha256=hashes,models=len(s),
            computed=status['computed'],omission_models=len(l),scientific_scope='descriptive exposure geometry only',
            outcome_accessed=False,strength_certified=False,automatic_retries=0,preflight_sha256=pre))
        print(co,'complete_frozen',status['computed'])
    except Exception:
        save(out/'ALERT.json',dict(status='stopped_no_retry',time=now(),cohort=co,traceback=traceback.format_exc()))
        raise
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    selection=parser.add_mutually_exclusive_group(required=True)
    selection.add_argument('--cohort',choices=CO)
    selection.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:test()
    else:run(args.cohort)
