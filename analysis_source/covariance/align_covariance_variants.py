"""One authorized recovery: reorder complete same-coordinate raw key blocks.

All QC, pairwise null statistics, likelihood and matrix logic are delegated to
the unchanged, SHA-pinned prior implementation. Only UKBB is rescanned. No raw
GWAS is altered; old frozen results are read-only. No process retry or reboot.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import time
import traceback

for _name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_name]='1'
import numpy as np
import pandas as pd

OLD=Path('H:/卒中血液代谢/机制深化_20261102/covariance_extension')
LEGACY=OLD/'code/estimate_pairwise_covariance.py'
LEGACY_SHA='7f3d7859992dd384fbb8c9aeeb66891204970fa718a5b48a23ad5c729be090af'
BLOCK_MAX_ROWS=100000


def digest(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def load_legacy(path=LEGACY):
    assert digest(path)==LEGACY_SHA,'Prior statistical implementation changed'
    spec=importlib.util.spec_from_file_location('unchanged_lambda_20261102',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def coordinate_arrays(frame):
    assert not frame[['chromosome','base_pair_location']].isna().any().any(),'Missing coordinate'
    chrom=frame.chromosome.to_numpy(dtype=np.int64)
    pos=frame.base_pair_location.to_numpy(dtype=np.int64)
    return chrom,pos


def check_coordinates(frames,previous=None):
    assert frames and all(len(d)>0 for d in frames.values()),'Empty active raw chunk'
    base=next(iter(frames.values()));chrom,pos=coordinate_arrays(base)
    forward=(chrom[1:]>chrom[:-1])|((chrom[1:]==chrom[:-1])&(pos[1:]>=pos[:-1]))
    assert forward.all(),'Coordinates not monotone; cannot carry complete block safely'
    if previous is not None:
        assert (int(chrom[0]),int(pos[0]))>=tuple(previous),'Coordinate order reversed between raw chunks'
    for trait,frame in frames.items():
        assert len(frame)==len(base),f'Unequal raw lengths {trait}'
        other_chrom,other_pos=coordinate_arrays(frame)
        assert np.array_equal(chrom,other_chrom) and np.array_equal(pos,other_pos),f'Coordinate sequence mismatch {trait}'
    return chrom,pos


def normalize_complete_frame(frame):
    """No allele normalization, flips or dropping: exact row permutation only."""
    n=len(frame)
    assert n>0
    chrom,pos=coordinate_arrays(frame)
    assert not frame[['effect_allele','other_allele']].isna().any().any(),'Missing exact-key allele; no imputation'
    ea=frame.effect_allele.to_numpy();oa=frame.other_allele.to_numpy()
    same=(chrom[1:]==chrom[:-1])&(pos[1:]==pos[:-1])
    tied=np.r_[same,False]|np.r_[False,same]
    indices=np.flatnonzero(tied);order=np.arange(n)
    if len(indices):
        lex=np.lexsort((oa[indices],ea[indices],pos[indices],chrom[indices]))
        order[indices]=indices[lex]
    ordered=frame.iloc[order].reset_index(drop=True)
    chrom2,pos2=coordinate_arrays(ordered)
    ea2=ordered.effect_allele.to_numpy();oa2=ordered.other_allele.to_numpy()
    duplicate=(chrom2[1:]==chrom2[:-1])&(pos2[1:]==pos2[:-1])&(ea2[1:]==ea2[:-1])&(oa2[1:]==oa2[:-1])
    assert not duplicate.any(),'Duplicate full key; pairing is not unique'
    return ordered,dict(rows=n,permuted_rows=int(np.count_nonzero(order!=np.arange(n))),
                        rows_at_multiple_allele_coordinates=int(tied.sum()))


def normalized_batches(readers,stop=None,audit=None):
    """Yield complete-coordinate batches across arbitrary equal-sized chunks.

The final coordinate group in every raw chunk is held, never treated as a
completed block. Strict coordinate-sequence and full-key equality are retained.
"""
    carry={};previous_raw=None;raw_rows=0;processed=0
    if audit is None:audit={}
    audit.setdefault('permuted_rows_by_trait',{trait:0 for trait in readers})
    audit.setdefault('max_carry_rows',0);audit.setdefault('coordinate_blocks_completed',0)
    def normalize(frames):
        result={}
        for trait,frame in frames.items():
            result[trait],facts=normalize_complete_frame(frame)
            audit['permuted_rows_by_trait'][trait]+=facts['permuted_rows']
        base=next(iter(result.values()))
        for trait,frame in result.items():
            for col in ('chromosome','base_pair_location','effect_allele','other_allele'):
                assert np.array_equal(base[col].to_numpy(),frame[col].to_numpy()),f'Full key set mismatch {trait}:{col}'
        chrom,pos=coordinate_arrays(base)
        same=(chrom[1:]==chrom[:-1])&(pos[1:]==pos[:-1])
        audit['coordinate_blocks_completed']+=int(len(base)-same.sum())
        return result
    while True:
        if stop:stop()
        raw={trait:next(reader,None) for trait,reader in readers.items()}
        if all(frame is None for frame in raw.values()):break
        assert all(frame is not None for frame in raw.values()),'Unequal EOF across UKBB sources'
        chrom,pos=check_coordinates(raw,previous_raw)
        previous_raw=(int(chrom[-1]),int(pos[-1]));raw_rows+=len(chrom)
        if carry:
            combined={trait:pd.concat([carry[trait],frame],ignore_index=True) for trait,frame in raw.items()}
        else:combined={trait:frame.reset_index(drop=True) for trait,frame in raw.items()}
        chrom,pos=check_coordinates(combined)
        not_last=(chrom!=chrom[-1])|(pos!=pos[-1])
        before=np.flatnonzero(not_last);split=int(before[-1])+1 if len(before) else 0
        carry={trait:frame.iloc[split:].copy().reset_index(drop=True) for trait,frame in combined.items()}
        assert len(next(iter(carry.values())))<=BLOCK_MAX_ROWS,'Coordinate block exceeds declared memory guard'
        audit['max_carry_rows']=max(audit['max_carry_rows'],len(chrom)-split)
        if split:
            complete={trait:frame.iloc[:split].copy() for trait,frame in combined.items()}
            processed+=split;yield normalize(complete)
    if carry:
        if stop:stop()
        processed+=len(next(iter(carry.values())));yield normalize(carry)
    assert processed==raw_rows,'Unaccounted carried rows'
    audit['raw_rows_per_source']=raw_rows;audit['processed_rows_per_source']=processed
    audit['exact_key_sets_complete_and_unique']=True


def prepare(outdir):
    legacy=load_legacy();root=Path(outdir).resolve();root.mkdir(parents=True,exist_ok=True)
    assert not (root/'protocol.json').exists(),'Recovery plan already exists; no overwrite'
    old_plan=legacy.read(OLD/'analysis/protocol.json')
    legacy.verify_manifest(OLD/'analysis/freezes/Ecov0_protocol.json')
    # Both independent prior passes must still match actual small output files.
    old_stat_freeze=legacy.verify_manifest(OLD/'analysis/freezes/EstBB_null_statistics.json')
    old_fit_freeze=legacy.verify_manifest(OLD/'analysis/freezes/EstBB_lambda_fit.json')
    assert old_stat_freeze['verification']['complete_scan_and_exact_row_alignment_passed']
    assert old_stat_freeze['verification']['sources']==11
    assert old_fit_freeze['verification']['technical_numerical_checks_passed']
    assert old_fit_freeze['verification']['lambda_cells']==57
    stats=legacy.read(OLD/'analysis/EstBB_null_Z_chromosome_statistics.json')
    estimates=legacy.read(OLD/'analysis/EstBB_lambda_estimates.json')
    assert len(stats['rows'])==1254 and len(estimates['rows'])==57
    backups=root/'backups';backups.mkdir()
    old_files=[('legacy_scientific_code.py',LEGACY),
        ('old_analysis_protocol.json',OLD/'analysis/protocol.json'),
        ('old_analysis_status.json',OLD/'analysis/status.json'),
        ('old_wrapper_status.json',OLD/'status.json'),('old_wrapper_ALERT.json',OLD/'ALERT.json'),
        ('EstBB_null_statistics_freeze.json',OLD/'analysis/freezes/EstBB_null_statistics.json'),
        ('EstBB_lambda_fit_freeze.json',OLD/'analysis/freezes/EstBB_lambda_fit.json'),
        ('EstBB_null_Z_chromosome_statistics.json',OLD/'analysis/EstBB_null_Z_chromosome_statistics.json'),
        ('EstBB_lambda_estimates.json',OLD/'analysis/EstBB_lambda_estimates.json')]
    backup_records=[]
    for name,source in old_files:
        target=backups/name;shutil.copy2(source,target)
        assert digest(target)==digest(source)
        backup_records.append({'old_path':str(source),'backup':legacy.small_record(target)})
    (root/'code').mkdir()
    dependency=root/'code/legacy_lambda_original.py';shutil.copy2(LEGACY,dependency)
    assert digest(dependency)==LEGACY_SHA
    for name in ('EstBB_null_Z_chromosome_statistics.json','EstBB_lambda_estimates.json'):
        shutil.copy2(backups/name,root/name);assert digest(root/name)==digest(backups/name)
    est_sources=[r for r in old_plan['sources'] if r['cohort']=='EstBB']
    assert len(est_sources)==11
    for src in est_sources:
        assert legacy.fingerprint(src['raw_path'])==src['raw_fingerprint_at_prepare'],'Frozen EstBB source fingerprint changed'
        assert digest(src['source_marker']['path'])==src['source_marker']['sha256']
    sources=[r for r in old_plan['sources'] if r['cohort']=='UKBB']
    assert len(sources)==11 and {r['trait'] for r in sources}==set(legacy.TRAITS)
    for src in sources:
        assert legacy.fingerprint(src['raw_path'])==src['raw_fingerprint_at_prepare'],'Raw source changed since original accepted plan'
        assert digest(src['source_marker']['path'])==src['source_marker']['sha256']
    plan={'at':legacy.now(),'label':'authorized_exact_same_coordinate_key_order_recovery_once',
        'implementation':legacy.small_record(__file__),'legacy_dependency':legacy.small_record(dependency),
        'backup_records':backup_records,'UKBB_sources':sources,
        'legacy_protocol_sha256':digest(OLD/'analysis/protocol.json'),
        'legacy_protocol_backup':str(backups/'old_analysis_protocol.json'),
        'future_E4_gate_path':old_plan['future_E4_gate_path'],
        'EstBB_source_reused':{'statistics':legacy.small_record(root/'EstBB_null_Z_chromosome_statistics.json'),
            'lambda_estimates':legacy.small_record(root/'EstBB_lambda_estimates.json'),
            'verified_old_freezes':[str(OLD/'analysis/freezes/EstBB_null_statistics.json'),str(OLD/'analysis/freezes/EstBB_lambda_fit.json')],
            'source_registry':est_sources,
            'sources_scanned_again':0,'estimates_fitted_again':0},
        'QC':old_plan['QC'],'fitting':old_plan['fitting'],
        'fixed_candidates':old_plan['fixed_candidates'],'traits':old_plan['traits'],'pairs':old_plan['pairs'],
        'primary_z_threshold':0.5,'sensitivity_z_thresholds':[0.25,1.0],
        'patch_scope':{'only_same_coordinate_full_key_order':True,'key':['chromosome','base_pair_location','effect_allele','other_allele'],
            'carry_final_coordinate_until_complete':True,'duplicate_or_different_key_sets':'fatal, no dropping',
            'coordinate_sequence_or_EOF_disagreement':'fatal, no fallback',
            'missing_key_alleles':'fatal, no imputation','swap_or_complement_or_beta_flip':False,
            'position_proxy_or_row_number_join':False,'original_QC_function_called_unchanged':True,
            'beta_SE_EAF_INFO_permuted_together':True,'max_coordinate_block_rows':BLOCK_MAX_ROWS},
        'scan':{'chunk_rows':25000,'expected_UKBB_rows':95729866,'sources':11,
                'max_worker_starts':1,'automatic_retries':0,'CPU_affinity_cores':1,'BLAS_threads':1,
                'windows_priority':'BelowNormal','no_OS_restart':True,'original_AD_and_E_read_only':True},
        'expected_lambda_cells':114,'expected_pcor_matrices':54,
        'claim_boundary':old_plan['claim_boundary'],
        'eta':{'UKBB_scan_hours':[1,3],'lambda_and_merge_hours':[0.1,0.5],
            'basis':'Observed EstBB11source scan ~700s for26.17m rows each; UKBB95.73m3.66x plus exact-key normalization overhead; no full rerun benchmark',
            'excludes':'54official jackknife followon or downstream scientific validation'}}
    legacy.immutable(root/'protocol.json',plan)
    legacy.freeze(root,'recovery0_protocol_and_backups',
        [root/'protocol.json',Path(__file__),dependency,*[Path(r['backup']['path']) for r in backup_records],
         root/'EstBB_null_Z_chromosome_statistics.json',root/'EstBB_lambda_estimates.json'],
        {'prepared_without_large_raw_scan':True,'old_EstBB57_reused_SHA_identical':True,
         'old_statistical_code_SHA_identical':True,'UKBB_sources_to_scan':11,'automatic_retries':0})
    legacy.save(root/'status.json',{'at':legacy.now(),'state':'prepared_not_started','scientific_pass':False,'automatic_retries':0})
    print(str(root/'protocol.json'),flush=True)


def scan_UKBB(root,plan,legacy):
    readers={};audit={};stats={};total=common=0;last_emit=0
    try:
        for src in plan['UKBB_sources']:
            assert legacy.fingerprint(src['raw_path'])==src['raw_fingerprint_at_prepare']
            assert digest(src['source_marker']['path'])==src['source_marker']['sha256']
            readers[src['trait']]=pd.read_csv(src['raw_path'],sep='\t',usecols=list(legacy.COLUMNS),
                chunksize=plan['scan']['chunk_rows'],compression='gzip',
                dtype={'chromosome':'int64','base_pair_location':'int64','effect_allele':str,'other_allele':str,
                       'beta':'float64','standard_error':'float64','effect_allele_frequency':'float64','info':'float64'})
        for frames in normalized_batches(readers,stop=lambda:legacy.stop_check(root),audit=audit):
            n,ok=legacy.add_chunk(frames,legacy.PAIRS,legacy.CUTS,stats);total+=n;common+=ok
            if total-last_emit>=1000000:
                legacy.save(root/'status.json',{'at':legacy.now(),'state':'scanning_UKBB_exact_key_blocks',
                    'actual_worker_pid':os.getpid(),'rows_per_source_processed':total,
                    'expected_rows_per_source':plan['scan']['expected_UKBB_rows'],
                    'scientific_pass':False,'automatic_retries':0});last_emit=total
    finally:
        for reader in readers.values():reader.close()
    assert total==audit['raw_rows_per_source']==plan['scan']['expected_UKBB_rows'],'Unexpected full UKBB row count'
    for src in plan['UKBB_sources']:
        assert legacy.fingerprint(src['raw_path'])==src['raw_fingerprint_at_prepare']
    rows=[]
    for first,second in legacy.PAIRS:
        for cut in legacy.CUTS:
            for chrom in range(1,23):
                v=stats.get((first,second,cut,chrom),np.zeros(6))
                rows.append({'trait1':first,'trait2':second,'z_threshold':cut,'chromosome':chrom,
                    **dict(zip(('n','A','B','C','sum_z1','sum_z2'),[int(v[0]),*map(float,v[1:])]))})
    path=root/'UKBB_null_Z_chromosome_statistics.json'
    legacy.immutable(path,{'cohort':'UKBB','rows':rows,'raw_rows_per_source':total,
        'autosomal_SNV_nonMHC_rows_per_source':common,'gzip_CRC_EOF_pass':True,
        'all11_exact_full_keys_within_complete_coordinate_blocks':True,
        'unpruned':True,'no_GWS_or_instrument_filter':True,'accepted_source_sha_reused_not_rehashed':True})
    alignment=root/'UKBB_exact_key_alignment_audit.json';legacy.immutable(alignment,audit)
    legacy.freeze(root,'UKBB_null_statistics',[path,alignment],
        {'complete_scan_and_exact_row_alignment_passed':True,'sources':11,
         'raw_rows_per_source':total,'statistic_cells':1254,'no_key_dropped_or_beta_flipped':True})
    return rows


def run(plan_path):
    plan_path=Path(plan_path).resolve();root=plan_path.parent
    plan=json.loads(plan_path.read_text(encoding='utf-8-sig'))
    assert digest(__file__)==plan['implementation']['sha256']
    legacy=load_legacy(plan['legacy_dependency']['path'])
    legacy.verify_manifest(root/'freezes/recovery0_protocol_and_backups.json')
    legacy.require_e4_gate(plan['future_E4_gate_path'])
    legacy.immutable(root/'worker_consumed_once.json',{'at':legacy.now(),'actual_worker_pid':os.getpid(),
        'parent_pid':os.getppid(),'plan_sha256':digest(plan_path),'automatic_retries':0})
    try:
        resources=legacy.lower_own_resources()
        legacy.immutable(root/'worker_identity.json',{'at':legacy.now(),'pid':os.getpid(),
            'actual_worker_pid':os.getpid(),'parent_pid':os.getppid(),'resources':resources})
        legacy.save(root/'status.json',{'at':legacy.now(),'state':'initializing_UKBB_recovery',
            'actual_worker_pid':os.getpid(),'scientific_pass':False,'automatic_retries':0})
        for name in ('statistics','lambda_estimates'):
            item=plan['EstBB_source_reused'][name]
            assert digest(item['path'])==item['sha256']
        for src in plan['EstBB_source_reused']['source_registry']:
            assert legacy.fingerprint(src['raw_path'])==src['raw_fingerprint_at_prepare']
            assert digest(src['source_marker']['path'])==src['source_marker']['sha256']
        est=legacy.read(root/'EstBB_lambda_estimates.json')['rows'];assert len(est)==57
        ukstats=scan_UKBB(root,plan,legacy)
        uk=legacy.fit_cohort(root,'UKBB',ukstats)
        all_est=est+uk;assert len(all_est)==114
        matrices=legacy.pcor_candidates('EstBB',est)+legacy.pcor_candidates('UKBB',uk)
        assert len(matrices)==54
        ep=root/'all114_lambda_estimates.json';mp=root/'pcor_matrices.json'
        legacy.immutable(ep,{'rows':all_est,'lambda_cells':114,'true_covariance_known':False,
                             'EstBB57_reused_not_refitted':True})
        legacy.immutable(mp,{'rows':matrices,'matrices':54,'PSD_projection_applied':False,
            'unqualified_retained':sum(not r['eligible_for_sensitivity'] for r in matrices),
            'all_are_exploratory_estimated_covariance_not_truth':True})
        reused=root/'EstBB_reuse_verification.json'
        legacy.immutable(reused,{'at':legacy.now(),'old_frozen_estimates_SHA_identical':True,
            'original_cohort':'EstBB','reused_lambda_cells':57,'EstBB_raw_files_rescanned':0,
            'EstBB_lambda_refits':0,'sources':plan['EstBB_source_reused']})
        legacy.freeze(root,'EstBB_verified_reuse',
            [root/'EstBB_null_Z_chromosome_statistics.json',root/'EstBB_lambda_estimates.json',reused],
            {'old_freezes_verified':True,'lambda_cells':57,'source_cohort_never_changed':True})
        final=legacy.freeze(root,'covariance_extension_complete',
            [plan_path,ep,mp,reused,*sorted((root/'freezes').glob('UKBB_*.json')),
             root/'freezes/EstBB_verified_reuse.json'],
            {'technical_accounting_passed':True,'lambda_cells':114,'triangular_matrices':54,
             'exact_key_recovery_only':True,'no_key_dropped_or_beta_flipped':True,
             'all_scientific_gates_preserved':True,'not_an_independence_certificate':True})
        legacy.immutable(root/'final_freeze.json',legacy.read(final))
        legacy.save(root/'status.json',{'at':legacy.now(),'state':'complete_technical_covariance_sensitivity_only',
            'actual_worker_pid':os.getpid(),'lambda_cells':114,'triangular_matrices':54,
            'scientific_pass':False,'automatic_retries':0})
    except BaseException as error:
        state='stopped_by_request_no_retry' if isinstance(error,legacy.StopRequested) else 'failed_not_retried'
        legacy.save(root/'status.json',{'at':legacy.now(),'state':state,'error':repr(error),
            'actual_worker_pid':os.getpid(),'traceback':traceback.format_exc(),
            'scientific_pass':False,'automatic_retries':0})
        raise


def main():
    ap=argparse.ArgumentParser();sub=ap.add_subparsers(dest='action',required=True)
    p=sub.add_parser('prepare');p.add_argument('--outdir',required=True)
    r=sub.add_parser('run');r.add_argument('--plan',required=True)
    args=ap.parse_args()
    if args.action=='prepare':prepare(args.outdir)
    else:run(args.plan)


if __name__=='__main__':main()
