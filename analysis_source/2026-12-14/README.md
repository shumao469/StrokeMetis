# StrokeMetis scientific analysis: source archive

This archive preserves the original scientific analysis scripts and subsequent ApoA-I, CKB I63, East Asian LD, BBJ and particle-load analysis scripts. It is an auditable source snapshot. It is **not yet a turnkey reproduction package**: several original drivers assume project-specific Windows/WSL paths, generated intermediate files, licensed or authorised inputs and site-specific executable locations. Adapting paths and obtaining the appropriate inputs and permissions are required; complete end-to-end execution in a clean environment has not been independently verified.

## Contents

- `original_1.0/`: original archive for 249-trait MR, multivariable analysis, covariance, regional colocalisation and TIA lipidomics. Its own manifest and `verify_archive.py` are retained unchanged.
- `additional/ApoA1_20261209/`: four-exposure instrument preparation, covariance estimation, preflight and recorded serial/parallel computation controllers.
- `additional/43_CKB_I63_candidate_MR_20261209/`: CKB outcome matching and MVMR input audit.
- `additional/44_CKB_ApoA1_four_exposure_20261209/`: CKB matching and four-exposure technical admission.
- `additional/44_CKB_EAS_LD_audit_20261209/`, `additional/44_CKB_matched_model_comparison_20261209/` and `additional/45_CKB_EAS_LD_sensitivity_20261209/`: LD, matched-model and East Asian LD sensitivity analyses and independent checks.
- `additional/45_CKB_optimizer_diagnostics_20261209/`: optimiser and jackknife checks.
- `additional/61_BBJ_EAS_instruments_CKB_replication_20261211/`: BBJ exposure instrument selection and CKB outcome analysis. BBJ supplies both instrument selection and exposure estimates; CKB supplies the independent outcome cohort.
- `additional/60_particle_load_attribution_20261211/`: original particle-load worker. This branch was not frozen and its exact-key admission is unresolved; it must not be used as a completed result.

Archive contents do not imply that every input, planned analysis or causal interpretation passed its scientific admission gate. BBJ/CKB outcome analysis, cross-ancestry analyses, and the TIA post-event model address distinct questions.

## Inputs and dependencies

Obtain GWAS summaries, LD reference, chain files, harmonised instruments and intermediate matrices from their original providers under their terms. CKB I63 is authorised separately. The archive excludes CKB decrypted data, participant-level data, credentials, private correspondence, access tokens, and runtime logs. See `original_1.0/README.md` for the earlier input and TIA command overview; review all hard-coded paths and commands before use. No personal access key is provided. Do not upload restricted data to a public repository.

The Q-heterogeneity wrapper sources MVMR 0.4.9 at commit `f31bdf861eab2d582c19014111d4d1a05a37b185`; the source describes its licence as GPL-3. Install the matching upstream release and comply with its licence; it is not redistributed here. Other dependencies include Python, NumPy, SciPy, pandas, scikit-learn, R, PLINK, `susieR`, `coloc`, `data.table` and `jsonlite`, as required by individual scripts. The full historical dependency environment is not verified. In particular, the TIA protocol records Python 3.13.7 and NumPy 1.26.4, a pairing outside the NumPy release's stated supported Python versions. The historical runtime build has not been established; do not treat those values as a validated reproducible environment.

## Verification

`FROZEN_HASH_CHECKS.json` records source files verified against previously frozen protocol or independent-audit SHA-256 values. The original archive's `verify_archive.py` verified 25 archive files and Python syntax. All included Python files were parsed successfully during preparation. `SHA256SUMS.json` lists hashes of the archive files at preparation; this checks file integrity, not scientific validity or complete execution. Files with no identified independent source hash are recorded as unverified provenance, rather than inferred to match a frozen run. Scripts and original configs retain historical paths for traceability and must be adapted before use.

## Analysis and reporting context

The CKB I63 analysis using EstBB instruments is cross-ancestry; the EAS LD sensitivity does not make the EstBB exposure ancestry matched. The BBJ-based CKB analysis uses the same BBJ data for selection and exposure effects. Covariance-conditioned Q-minimisation and particle-load analyses retain the admission and interpretation limits recorded in their audits. TIA classification is post-TIA internal cross-validation, distinct from a prospective first-stroke risk model.
