# StrokeMetis analysis code archive

Version 1.0 accompanies *Mapping 249 circulating metabolic traits to stroke through human genetics*. It records the analysis source and parameters for the metabolome-wide MR screen, matched-instrument lipid models, exposure-error covariance analysis, signal-level colocalisation and TIA lipidomics evaluation. The SHA-256 manifest identifies archived files and traces configuration extracts to the study protocols.

| Location | Analysis |
| --- | --- |
| mr/ | GWAS harmonisation and LD selection, univariable MR, matched-instrument multivariable MR, IVW cross-checks |
| covariance/ | Exposure-error correlations, exact-key alignment and Q-minimisation |
| coloc/ | Regional input construction, SuSiE fine-mapping, matching and colocalisation |
| tia/ | Primary nested cross-validation and same-cohort sensitivity analyses |
| configs/ | Documented analysis parameters and source identifiers |

## Inputs and software

Obtain the GWAS summaries and LD reference through the sources listed in the manuscript and supplement. Follow each provider's access, attribution and redistribution conditions. The MR, covariance and colocalisation drivers preserve the original Windows and WSL path conventions. Configure their input, working and output directories for the authorised analysis environment. The study environment provides the authorised GWAS and LD inputs, cross-build chain files and the indexed and regional inputs generated during the preceding stages.

The covariance analysis uses MVMR 0.4.9, identified by [commit f31bdf861eab2d582c19014111d4d1a05a37b185](https://github.com/WSpiller/MVMR/tree/f31bdf861eab2d582c19014111d4d1a05a37b185). The regional analysis uses R 4.6.0, susieR 0.14.2, coloc 6.0.2, data.table 1.18.4 and jsonlite 2.0.0. The TIA protocol records Python 3.13.7, NumPy 1.26.4, SciPy 1.16.3 and scikit-learn 1.7.2. Configure compatible runtimes and dependencies for the target machine.

Obtain the public CSV 41598_2023_40838_MOESM1_ESM.csv from the [TIA lipidomics study](https://www.nature.com/articles/s41598-023-40838-7). The primary script verifies the input file against its archived SHA-256 before analysis. Use separate output directories to preserve the predictions for the sensitivity analysis.

```sh
python tia/run_tia_benchmark.py --data /path/to/41598_2023_40838_MOESM1_ESM.csv --out ./tia_primary
python tia/tia_preprocessing_sensitivity.py --data /path/to/41598_2023_40838_MOESM1_ESM.csv --pilot ./tia_primary --out ./tia_sensitivity
```

## Archive verification

Run `python verify_archive.py` after unpacking. The verifier checks file hashes and Python syntax. Analysis data and individual prediction outputs are obtained or generated under the applicable source conditions.
