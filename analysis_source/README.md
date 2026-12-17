# Scientific analysis source

The analysis modules cover metabolome-wide Mendelian randomization, matched lipid adjustment, exposure covariance, regional colocalisation, ApoA-I, CKB, BBJ and TIA analyses.

| Directory | Content |
| --- | --- |
| mr | Instrument selection and MR models |
| covariance | Exposure-error covariance and multivariable MR |
| coloc | Regional genetic signal analysis |
| tia | TIA lipidomic prediction and sensitivity analyses |
| configs | Analysis parameters and source identifiers |
| ckb | CKB outcome comparisons and diagnostics |
| bbj | BBJ exposure analyses |
| apoa1 | ApoA-I adjustment |
| particle | Particle composition and covariance diagnostics |

## Inputs and execution

Obtain authorised GWAS, LD reference and clinical inputs from the providers listed in [Data sources](../DATA_SOURCES.md). Configure local input and output paths in the relevant modules. Some analyses require upstream harmonised files and R packages. The scripts document the study workflow and require the corresponding source data and dependencies.

The TIA analysis uses the public supplementary CSV from the [lipidomics study](https://doi.org/10.1038/s41598-023-40838-7). See the command-line options in the TIA modules. R analyses use MVMR, coloc, susieR and data.table where applicable.

Run the source integrity check from this directory with `python -B verify_source.py`. The checksum manifest covers the scientific source files.
