"""Frozen, one-shot covariance sensitivity extension. No original A-D writes.

prepare reads only small metadata/freeze files. run scans fixed 22 accepted raw
GWASs once, after a separately verified all-E4 gate. No download or retry.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

for _name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_name]='1'
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

CANDIDATES=('ApoB_by_ApoA1','HDL_C','L_VLDL_FC_pct','M_HDL_C','M_HDL_CE',
            'M_HDL_L','S_HDL_PL_pct','S_VLDL_CE_pct','XS_VLDL_FC_pct')
CONTROLS=('ApoB','Total_TG')
TRAITS=tuple(sorted(CANDIDATES+CONTROLS))
PAIRS=tuple(sorted(set(tuple(sorted((t,c))) for t in CANDIDATES for c in CONTROLS)
                   | {tuple(sorted(CONTROLS))}))
CUTS=(0.25,0.5,1.0)
KEY_COLUMNS=('chromosome','base_pair_location','effect_allele','other_allele')
COLUMNS=KEY_COLUMNS+('beta','standard_error','effect_allele_frequency','info')
EXPECTED_ROWS={'EstBB':26173594,'UKBB':95729866}
DATA=Path('H:/卒中血液代谢/全代谢GWAS系统筛选_20261008')
CTRL=Path('H:/卒中血液代谢/阶段AD自动执行_20261016')
OFFICIAL=Path('E:/卒中血液代谢/遗传复制推进_20260930/official_est_lambda.R')
OFFICIAL_SHA='91055ac13e68288cc969b2d06fa7763031b19e86e4b0a9e5e4dfab5461496d69'
OFFICIAL_URL='https://raw.githubusercontent.com/amandaforde/mr.simss/22439bb9783dbace228ae74113b2c7b3f573ea93/R/est_lambda.R'


def now(): return datetime.now().astimezone().isoformat()
def read(path): return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def immutable(path,obj):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x',encoding='utf-8') as stream:
        json.dump(obj,stream,ensure_ascii=False,indent=2,allow_nan=False)
        stream.flush(); os.fsync(stream.fileno())


def save(path,obj):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+f'.{os.getpid()}.{time.time_ns()}.tmp')
    with temp.open('x',encoding='utf-8') as stream:
        json.dump(obj,stream,ensure_ascii=False,indent=2,allow_nan=False)
        stream.flush(); os.fsync(stream.fileno())
    os.replace(temp,path)


def fingerprint(path):
    stat=Path(path).stat()
    return {'bytes':stat.st_size,'mtime_ns':stat.st_mtime_ns}


def small_record(path):
    path=Path(path).resolve()
    return {'path':str(path),'size':path.stat().st_size,'sha256':sha(path)}


def verify_manifest(path):
    obj=read(path)
    for row in obj['files']:
        p=Path(row['path'])
        assert p.stat().st_size==row.get('size',row.get('bytes')),str(p)
        assert sha(p)==row['sha256'],str(p)
    return obj


def freeze(root,label,files,facts):
    p=root/'freezes'/f'{label}.json'
    immutable(p,{'label':label,'at':now(),'files':[small_record(f) for f in files],
                 'verification':facts,'scientific_independence_certification':False})
    return p


def require_e4_gate(path):
    gate=verify_manifest(path)
    assert gate['verification']['all_E4_point_jobs_frozen'] is True
    assert gate['verification']['point_jobs']==11988
    return gate


class StopRequested(RuntimeError):
    pass


def stop_check(root):
    if (root/'STOP_REQUESTED').exists() or (root.parent/'STOP_REQUESTED').exists():
        raise StopRequested('Explicit stop marker observed; no process retry')


def prepare(outdir,gate):
    root=Path(outdir).resolve(); root.mkdir(parents=True,exist_ok=True)
    assert not (root/'protocol.json').exists(),'Protocol exists; no overwrite'
    assert len(PAIRS)==19 and len(TRAITS)==11
    assert sha(OFFICIAL)==OFFICIAL_SHA,'Official source snapshot changed'
    queue=DATA/'queue_498.csv'; sources=pd.read_csv(queue).to_dict('records')
    final=CTRL/'freezes/final_AB_acceptance_20261021_complete.json'
    final_obj=read(final)
    assert final_obj['verification_passed'] and final_obj['verification']['A498_and_B5976_independently_verified']
    pinned_final={r['path']:r['sha256'] for r in final_obj['files']}
    selected=[]
    for cohort in ('EstBB','UKBB'):
        for trait in TRAITS:
            matches=[r for r in sources if r['cohort']==cohort and r['trait']==trait]
            assert len(matches)==1
            s=matches[0]; acc=s['accession']
            marker=DATA/'freezes'/f'03_full_GWAS_{acc}.json'
            assert sha(marker)==pinned_final[str(marker)]
            m=read(marker); assert m['verification_passed'] and m['verification']['passed']
            raw=[r for r in m['files'] if r['path'].endswith('.tsv.gz') and 'all_genomewide' not in r['path']]
            assert len(raw)==1
            r=raw[0]; p=Path(r['path'])
            assert p.stat().st_size==r['bytes']==int(s['bytes'])
            audit_path=DATA/'exposure_instruments'/f'{acc}_full_scan_audit.json'
            audit=read(audit_path)
            assert audit['sha256']==r['sha256'] and audit['rows_scanned']==EXPECTED_ROWS[cohort]
            assert audit['publisher_MD5_pass'] and audit['gzip_CRC_to_EOF']
            selected.append({'trait':trait,'cohort':cohort,'accession':acc,'raw_path':str(p),
                'accepted_raw_sha256':r['sha256'],'accepted_raw_bytes':r['bytes'],
                'raw_fingerprint_at_prepare':fingerprint(p),
                'expected_rows':EXPECTED_ROWS[cohort],'source_marker':small_record(marker),
                'source_scan_audit':small_record(audit_path)})
    protocol={'at':now(),'label':'fixed11_two_cohort_exploratory_lambda_extension',
        'implementation':small_record(__file__),'official_source':small_record(OFFICIAL),
        'official_source_url':OFFICIAL_URL,'queue':small_record(queue),'final_AB_marker':small_record(final),
        'future_E4_gate_path':str(Path(gate).resolve()),'sources':selected,
        'fixed_candidates':list(CANDIDATES),'controls':list(CONTROLS),'traits':list(TRAITS),
        'pairs':[list(p) for p in PAIRS],'primary_z_threshold':0.5,'sensitivity_z_thresholds':[0.25,1.0],
        'expected_lambda_cells':114,'expected_triangular_pcor_candidates':54,
        'QC':{'legacy_stage5_identical':True,'autosomes':[1,22],
              'exclude_GRCh38_MHC_chr6_bp_inclusive':[25000000,35000000],
              'biallelic_ACGT_SNV':True,'palindromic_SNV_excluded':False,
              'finite_Z_and_positive_SE':True,'each_exposure_MAF_min_inclusive':0.01,
              'each_exposure_INFO_min_inclusive':0.8,'F_filter':False,'GWAS_P_filter':False,
              'pairwise_null_selection':'both abs(Z)<fixed cut; same exact effect/other allele row required'},
        'scan':{'chunk_rows':25000,'workers':1,'same_cohort_all11_rows_exact_key_required':True,
                'early_or_unequal_EOF':'fatal stop, no join fallback, no retry',
                'gzip_CRC_to_EOF_required':True,'source_raw_SHA':'accepted frozen A SHA reused; no additional full rehash',
                'source_stat_fingerprint_before_after_required':True,
                'independent_reference_pruned_list_found':False,
                'unpruned_matches_official_recommendation':True,
                'existing_C_sparse_disallowed':'It is P-selected union of GWS instruments, not an unselected null panel'},
        'fitting':{'same_official_truncated_BVN_objective':True,'mean':[0,0],'untruncated_marginal_variances':[1,1],
                   'lambda_bounds':[-0.995,0.995],'primary_quadrature_order':80,'check_order':120,
                   'quadrature_abs_tolerance':1e-5,'optimizer_xatol':1e-10,
                   'leave_one_chromosome_out':'range sensitivity only; NOT confidence interval',
                   'boundary_abs_lambda':0.99,'PSD_projection':False,
                   'minimum_eigenvalue_for_followon':1e-10,
                   'model_covariance':'pcor=estimated lambda, not measured covariance; true_covariance_known=false'},
        'runtime':{'BLAS_threads':1,'CPU_affinity_cores':1,'windows_priority':'BelowNormal',
                   'automatic_retries':0,'max_worker_starts':1,'GPU':False,'no_OS_restart':True,
                   'order':'only after original E4 all11988 point jobs frozen; E5 may run separately on1core'},
        'claim_boundary':['post-results exploratory sensitivity; candidate selection not independent',
            'true covariance, overlap, endpoint equivalence and mechanistic/causal independence not certified',
            'LD and approximate null assumptions retained; no leave-chromosome confidence claim',
            'no choosing favorable threshold or matrix; original AD multiplicity unchanged'],
        'eta':{'unbenchmarked_scan_hours':[2,8],'unbenchmarked_fit_hours':[0.25,2],
               'basis':'22 compressed sources 46.68GB,1.341b total variant rows; sequential1CPU parsing; revise using actual throughput'}}
    immutable(root/'protocol.json',protocol)
    freeze(root,'Ecov0_protocol', [root/'protocol.json',Path(__file__),OFFICIAL,queue,final],
           {'prepared_without_raw_GWAS_scan':True,'sources':22,'lambda_cells':114,'automatic_retries':0})
    save(root/'status.json',{'at':now(),'state':'prepared_not_started','scientific_pass':False})
    print(str(root/'protocol.json'),flush=True)


def add_chunk(frames,pairs,cuts,stats):
    """Strict aligned-row sufficient statistics; identical QC to legacy stage5."""
    base=next(iter(frames.values())); n=len(base)
    assert all(len(d)==n for d in frames.values()),'Unequal row chunk lengths'
    z={}; valid={}
    for trait,d in frames.items():
        for col in KEY_COLUMNS:
            assert np.array_equal(base[col].to_numpy(),d[col].to_numpy()),f'Row/key mismatch {trait}:{col}'
        beta=d['beta'].to_numpy(dtype=float); se=d['standard_error'].to_numpy(dtype=float)
        with np.errstate(divide='ignore',invalid='ignore'):
            z[trait]=beta/se
        af=d['effect_allele_frequency'].to_numpy(dtype=float)
        info=d['info'].to_numpy(dtype=float)
        valid[trait]=np.isfinite(z[trait])&(se>0)&(af>=.01)&(af<=.99)&(info>=.8)
    chrom=base['chromosome'].to_numpy(dtype=np.int64)
    pos=base['base_pair_location'].to_numpy(dtype=np.int64)
    snv=base['effect_allele'].isin(list('ACGT')).to_numpy()&base['other_allele'].isin(list('ACGT')).to_numpy()
    common=snv&(chrom>=1)&(chrom<=22)&~((chrom==6)&(pos>=25000000)&(pos<=35000000))
    # same-allele ACGT would not represent a biallelic SNV; fail rather than silently repair.
    assert not np.any(common&(base['effect_allele'].to_numpy()==base['other_allele'].to_numpy()))
    for first,second in pairs:
        ok=common&valid[first]&valid[second]
        for cut in cuts:
            selected=ok&(np.abs(z[first])<cut)&(np.abs(z[second])<cut)
            for ch in np.unique(chrom[selected]):
                mask=selected&(chrom==ch); a=z[first][mask]; b=z[second][mask]
                values=np.array([len(a),np.dot(a,a),np.dot(a,b),np.dot(b,b),a.sum(),b.sum()],dtype=float)
                key=(first,second,float(cut),int(ch))
                stats.setdefault(key,np.zeros(6))[:] += values
    return n,int(common.sum())


_QUAD={}
def log_integral(rho,cut,order=80):
    key=(float(cut),int(order))
    if key not in _QUAD:
        nodes,weights=leggauss(order); v=nodes*cut; logw=np.log(weights*cut)
        x,y=np.meshgrid(v,v,indexing='ij')
        _QUAD[key]=(x*x+y*y,x*y,logw[:,None]+logw[None,:])
    squares,cross,logweights=_QUAD[key]
    den=2*(1-rho*rho)
    return float(logsumexp(logweights-(squares-2*rho*cross)/den))


def estimate(n,A,B,C,cut,order=80):
    assert n>0 and A>=0 and C>=0 and B*B<=A*C*(1+1e-10)
    def objective(rho):
        den=2*(1-rho*rho)
        return (A-2*rho*B+C)/den+n*log_integral(rho,cut,order)
    fit=minimize_scalar(objective,bounds=(-.995,.995),method='bounded',options={'xatol':1e-10})
    assert fit.success and np.isfinite(fit.x),'Conditional likelihood numerical failure'
    return float(fit.x)


def pcor_candidates(cohort,estimates):
    lookup={(tuple(sorted((r['trait1'],r['trait2']))),float(r['z_threshold'])):r for r in estimates}
    rows=[]
    for target in CANDIDATES:
        traits=[target,*CONTROLS]
        for cut in CUTS:
            matrix=np.eye(3); input_rows=[]
            for i in range(3):
                for j in range(i):
                    row=lookup[(tuple(sorted((traits[i],traits[j]))),cut)]
                    input_rows.append(row)
                    matrix[i,j]=matrix[j,i]=row['lambda_est']
            minimum=float(np.linalg.eigvalsh(matrix).min())
            eligible=minimum>1e-10 and all(not r['boundary'] for r in input_rows)
            rows.append({'cohort':cohort,'target':target,'trait':target,'z_threshold':cut,'traits':traits,
                         'matrix':matrix.tolist(),'pcor':matrix.tolist(),'min_eigenvalue':minimum,'PSD_unprojected':minimum>=0,
                         'positive_definite':minimum>0,'PSD_projection_applied':False,
                         'followon_minimum_eigenvalue_required':1e-10,
                         'all_pair_estimates_interior':all(not r['boundary'] for r in input_rows),
                         'eligible_for_sensitivity':eligible,'true_covariance_known':False,
                         'status':'eligible_sensitivity' if eligible else 'not_estimable_non_PSD_or_boundary',
                         'covariance_label':'expanded_truncated_normal_lambda_sensitivity',
                         'causal_independence_certified':False})
    return rows


def lower_own_resources():
    if sys.platform=='win32':
        import ctypes
        from ctypes import wintypes
        kernel=ctypes.WinDLL('kernel32',use_last_error=True)
        kernel.GetCurrentProcess.restype=wintypes.HANDLE
        kernel.SetPriorityClass.argtypes=[wintypes.HANDLE,wintypes.DWORD]
        kernel.SetPriorityClass.restype=wintypes.BOOL
        kernel.GetProcessAffinityMask.argtypes=[wintypes.HANDLE,ctypes.POINTER(ctypes.c_size_t),ctypes.POINTER(ctypes.c_size_t)]
        kernel.SetProcessAffinityMask.argtypes=[wintypes.HANDLE,ctypes.c_size_t]
        handle=kernel.GetCurrentProcess(); current=ctypes.c_size_t(); system=ctypes.c_size_t()
        assert kernel.SetPriorityClass(handle,0x4000),'Cannot lower own process priority'
        assert kernel.GetProcessAffinityMask(handle,ctypes.byref(current),ctypes.byref(system))
        first=current.value&-current.value
        assert first and kernel.SetProcessAffinityMask(handle,first),'Cannot bind own worker to one CPU'
        return {'cores':1,'affinity_mask':first,'priority':'BelowNormal'}
    if hasattr(os,'sched_getaffinity'):
        core=min(os.sched_getaffinity(0)); os.sched_setaffinity(0,{core}); os.nice(10)
        return {'cores':1,'core':core,'nice_increment':10}
    raise RuntimeError('Single-core resource control unavailable; do not start scan')


def scan_cohort(root,protocol,cohort):
    sources=[r for r in protocol['sources'] if r['cohort']==cohort]
    assert len(sources)==11
    readers={}; stats={}; total=common=0; last_emit=0
    for s in sources:
        assert fingerprint(s['raw_path'])==s['raw_fingerprint_at_prepare'],'Source changed since prepare'
        marker=s['source_marker']; assert sha(marker['path'])==marker['sha256']
        readers[s['trait']]=pd.read_csv(s['raw_path'],sep='\t',usecols=list(COLUMNS),
            chunksize=protocol['scan']['chunk_rows'],compression='gzip',
            dtype={'chromosome':'int64','base_pair_location':'int64','effect_allele':str,'other_allele':str,
                   'beta':'float64','standard_error':'float64','effect_allele_frequency':'float64','info':'float64'})
    try:
        while True:
            stop_check(root)
            frames={trait:next(reader,None) for trait,reader in readers.items()}
            if all(v is None for v in frames.values()):break
            assert all(v is not None for v in frames.values()),'Unequal EOF across same-cohort GWAS'
            n,ok=add_chunk(frames,PAIRS,CUTS,stats); total+=n; common+=ok
            if total-last_emit>=1000000:
                save(root/'status.json',{'at':now(),'state':'scanning_fixed_null_sources','cohort':cohort,
                     'rows_per_source_scanned':total,'expected_rows_per_source':EXPECTED_ROWS[cohort],
                     'scientific_pass':False,'automatic_retries':0});last_emit=total
    finally:
        for reader in readers.values():reader.close()
    assert total==EXPECTED_ROWS[cohort],f'Unexpected EOF row count {cohort}:{total}'
    for s in sources:
        assert fingerprint(s['raw_path'])==s['raw_fingerprint_at_prepare'],'Source changed during scan'
    rows=[]
    for first,second in PAIRS:
        for cut in CUTS:
            stop_check(root)
            for chromosome in range(1,23):
                v=stats.get((first,second,cut,chromosome),np.zeros(6))
                rows.append(dict(trait1=first,trait2=second,z_threshold=cut,chromosome=chromosome,
                                 **dict(zip(('n','A','B','C','sum_z1','sum_z2'),[int(v[0]),*map(float,v[1:])]))))
    path=root/f'{cohort}_null_Z_chromosome_statistics.json'
    immutable(path,{'cohort':cohort,'rows':rows,'raw_rows_per_source':total,
        'autosomal_SNV_nonMHC_rows_per_source':common,'gzip_CRC_EOF_pass':True,
        'all11_exact_effect_other_allele_rows_aligned':True,'accepted_source_sha_reused_not_rehashed':True,
        'unpruned':True,'no_GWS_or_instrument_filter':True,'pair_null_thresholds':list(CUTS)})
    freeze(root,f'{cohort}_null_statistics',[path],{'complete_scan_and_exact_row_alignment_passed':True,
             'sources':11,'raw_rows_per_source':total,'statistic_cells':1254})
    return rows


def fit_cohort(root,cohort,rows):
    output=[]
    for first,second in PAIRS:
        for cut in CUTS:
            stop_check(root)
            group=[r for r in rows if r['trait1']==first and r['trait2']==second and r['z_threshold']==cut]
            assert len(group)==22
            values=np.array([[r[c] for c in ('n','A','B','C')] for r in group],dtype=float)
            totals=values.sum(axis=0); estimate80=estimate(*totals,cut,80); estimate120=estimate(*totals,cut,120)
            assert abs(estimate80-estimate120)<1e-5,'Quadrature sensitivity failed'
            leave=[]
            for vector in values:
                if totals[0]-vector[0]>0:
                    leave.append(estimate(*(totals-vector),cut,80))
            assert len(leave)==22,'Missing chromosome-omission estimate'
            output.append({'cohort':cohort,'trait1':first,'trait2':second,'z_threshold':cut,
                'n_null':int(totals[0]),'lambda_est':estimate80,'lambda_check_order120':estimate120,
                'quadrature_abs_difference':abs(estimate80-estimate120),
                'leave_chr_out_min':min(leave),'leave_chr_out_max':max(leave),
                'leave_chr_out_is_CI':False,'boundary':abs(estimate80)>.99,
                'unpruned':True,'true_covariance_known':False,'independence_certified':False})
    path=root/f'{cohort}_lambda_estimates.json';immutable(path,{'rows':output,'lambda_cells':57})
    freeze(root,f'{cohort}_lambda_fit',[path],{'technical_numerical_checks_passed':True,'lambda_cells':57})
    return output


def run(plan_path):
    plan_path=Path(plan_path).resolve();root=plan_path.parent;protocol=read(plan_path)
    assert sha(__file__)==protocol['implementation']['sha256'],'Implementation not frozen plan version'
    verify_manifest(root/'freezes/Ecov0_protocol.json')
    require_e4_gate(protocol['future_E4_gate_path'])
    immutable(root/'worker_consumed_once.json',{'at':now(),'pid':os.getpid(),
              'plan_sha256':sha(plan_path),'automatic_retries':0})
    try:
        resources=lower_own_resources()
        immutable(root/'worker_identity.json',{'at':now(),'pid':os.getpid(),'resources':resources})
        save(root/'status.json',{'at':now(),'state':'initializing_fixed_sources',
             'pid':os.getpid(),'scientific_pass':False,'automatic_retries':0})
        all_estimates=[];matrices=[]
        for cohort in ('EstBB','UKBB'):
            rows=scan_cohort(root,protocol,cohort)
            estimates=fit_cohort(root,cohort,rows)
            all_estimates.extend(estimates);matrices.extend(pcor_candidates(cohort,estimates))
        assert len(all_estimates)==114 and len(matrices)==54
        estimates_path=root/'all114_lambda_estimates.json';matrix_path=root/'pcor_matrices.json'
        immutable(estimates_path,{'rows':all_estimates,'lambda_cells':114,'true_covariance_known':False})
        immutable(matrix_path,{'rows':matrices,'matrices':54,'PSD_projection_applied':False,
                              'unqualified_retained':sum(not r['eligible_for_sensitivity'] for r in matrices),
                              'all_are_exploratory_estimated_covariance_not_truth':True})
        immutable(root/'triangular_pcor_candidates.json',read(matrix_path))
        final_manifest=freeze(root,'covariance_extension_complete',
               [plan_path,estimates_path,matrix_path,*sorted((root/'freezes').glob('EstBB_*.json')),
                *sorted((root/'freezes').glob('UKBB_*.json'))],
               {'technical_accounting_passed':True,'lambda_cells':114,'triangular_matrices':54,
                'all_scientific_gates_preserved':True,'not_an_independence_certificate':True})
        immutable(root/'final_freeze.json',read(final_manifest))
        save(root/'status.json',{'at':now(),'state':'complete_technical_covariance_sensitivity_only',
             'lambda_cells':114,'triangular_matrices':54,'scientific_pass':False,'automatic_retries':0})
    except BaseException as error:
        save(root/'status.json',{'at':now(),'state':'stopped_by_request_no_retry' if isinstance(error,StopRequested) else 'failed_not_retried','error':repr(error),
             'traceback':traceback.format_exc(),'scientific_pass':False,'automatic_retries':0})
        raise


def main():
    ap=argparse.ArgumentParser();sub=ap.add_subparsers(dest='action',required=True)
    prep=sub.add_parser('prepare');prep.add_argument('--outdir',required=True);prep.add_argument('--gate',required=True)
    worker=sub.add_parser('run');worker.add_argument('--plan',required=True)
    args=ap.parse_args()
    if args.action=='prepare':prepare(args.outdir,args.gate)
    else:run(args.plan)


if __name__=='__main__':main()
