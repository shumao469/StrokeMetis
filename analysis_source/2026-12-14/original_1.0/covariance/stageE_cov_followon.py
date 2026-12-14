"""Fixed 54-slot data-informed covariance sensitivities, never reselecting traits.

Called only by the frozen covariance extension after its source/MLE freeze.
Uses the same official qhet driver and keeps non-PSD/boundary slots unresolved.
No new estimator; this does not remove exposure-outcome overlap or prove causality.
"""
from pathlib import Path
import argparse,importlib.util,hashlib,json,os,shutil,sys,traceback

MAIN=Path('H:/卒中血液代谢/机制深化_20261102')
CANDIDATES=['ApoB_by_ApoA1','HDL_C','L_VLDL_FC_pct','M_HDL_C','M_HDL_CE',
            'M_HDL_L','S_HDL_PL_pct','S_VLDL_CE_pct','XS_VLDL_FC_pct']
ENDPOINTS={'EstBB':'GCST90104540','UKBB':'finngen_R7_I9_STR_EXH'}

def load_controller():
    p=MAIN/'code/stageE_controller.py'
    spec=importlib.util.spec_from_file_location('frozen_stageE_helpers',p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m

def slots():
    return [(t,c,z) for t in CANDIDATES for c in ('EstBB','UKBB') for z in (.25,.5,1.)]

def run(extension):
    s=load_controller(); s.verify_manifest(MAIN/'freezes/E0_protocol_code_and_inputs.json')
    root=extension/'followon';root.mkdir(exist_ok=True)
    # Nonce gate and global one-shot start are managed by the extension waiter.
    s.immutable(root/'STARTED_ONCE.json',dict(created_at=s.now(),actual_pid=os.getpid(),
                original_AD_unchanged=True,automatic_retries=0,planned_slots=54))
    source=extension/'analysis/pcor_matrices.json'; a=s.read(source)
    rr=a['rows'];assert len(rr)==54
    indexed={(r['trait'],r['cohort'],float(r['z_threshold'])):r for r in rr}
    assert set(indexed)==set(slots())
    jobs=s.read(MAIN/'jobs/point_jobs.json')['jobs']
    base={(j['trait'],j['cohort']):j for j in jobs if j.get('rho')==0
          and j['trait'] in CANDIDATES and j['excluded']=='none' and j['outcome']==ENDPOINTS[j['cohort']]}
    assert len(base)==18
    # Make all operational dependencies immutable before the first real fit.
    shutil.copytree(MAIN/'code/official_MVMR_0.4.9',root/'code/official_MVMR_0.4.9')
    shutil.copy2(MAIN/'code/stageE_qhet_batch.R',root/'code/stageE_qhet_batch.R')
    s.ROOT=root
    s.freeze('F0_lambda_matrix_inputs',[source,MAIN/'jobs/point_jobs.json',
             MAIN/'code/stageE_controller.py',*[p for p in (root/'code').rglob('*') if p.is_file()]],
             dict(planned_slots54=True,no_P_value_selection=True,covariance_known=False))
    results=[]
    for i,key in enumerate(slots()):
        r=indexed[key];t,c,z=key
        if (extension/'STOP_REQUESTED').exists():
            s.save(root/'status.json',dict(state='stopped_no_auto_resume',completed=len(results),total=54))
            return
        if r['status']!='eligible_sensitivity':
            results.append(dict(trait=t,cohort=c,z_threshold=z,status='not_estimable_covariance_gate',
                                reason=r['status'],independence_certified=False))
            continue
        assert r['PSD_projection_applied'] is False and r['min_eigenvalue']>1e-10
        assert r['traits']==[t,'ApoB','Total_TG']
        matrix=s.np.asarray(r['matrix'],float)
        assert matrix.shape==(3,3) and s.np.isfinite(matrix).all()
        assert s.np.max(s.np.abs(matrix-matrix.T))<1e-10
        assert s.np.min(s.np.linalg.eigvalsh(matrix))>1e-10
        b=dict(base[(t,c)]);b.pop('rho',None)
        b.update(job_id=f'{t}__{c}__newLambda{z:g}__jackknife',ci_method='jackknife',
             pcor=r['matrix'],pcor_traits=r['traits'],z_threshold=z,
             covariance_label='fixed_11_trait_two_cohort_truncated_normal_lambda_estimate')
        s.save(root/'status.json',dict(updated_at=s.now(),state='running_fixed_54_CI',
               completed=len(results),total=54,current=b['job_id'],automatic_retries=0))
        out=s.run_batch([b],f'F_CI_{i+1:02d}',7200)
        results.append(dict(trait=t,cohort=c,z_threshold=z,**out['jobs'][0]))
    assert len(results)==54
    s.save(root/'results/final_54_covariance_sensitivities.json',dict(created_at=s.now(),rows=results,
          complete=True,scientific_independence_certification=False,original_Holm_preserved=True,
          pcor_primary_threshold=.5,other_thresholds_sensitivity_only=True,
          covariance_estimated_not_known=True,exposure_outcome_covariance_assumed_zero=True,
          severe_weak_identification_and_directional_pleiotropy_not_guaranteed_robust=True))
    s.freeze('F54_final_accounting',[root/'results/final_54_covariance_sensitivities.json'],
             dict(all54_slots_accounted=True,failed_and_ineligible_retained=True))
    s.save(root/'status.json',dict(updated_at=s.now(),state='complete_technical_not_scientific_certification',
                                 completed=54,total=54,automatic_retries=0))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--extension',type=Path,required=True)
    a=ap.parse_args()
    try: run(a.extension)
    except BaseException as e:
        p=a.extension/'followon';p.mkdir(exist_ok=True)
        (p/'ALERT.json').write_text(json.dumps(dict(state='failed_not_retried',error=repr(e),
             traceback=traceback.format_exc(),automatic_retries=0),ensure_ascii=False,indent=2),encoding='utf-8')
        raise
