# StrokeMetis
<img width="700" height="260" alt="image" src="https://github.com/user-attachments/assets/f81f58c2-3cd0-4da7-a5a3-6c950ac9b86a" />

**Stroke Metabolomics Evidence Triangulation and Identification System**

StrokeMetis provides documentation, worked examples and command-line utilities for studying circulating metabolic traits in relation to stroke.

## Quickstart

Run the following commands from the repository root with Python 3.11 or later. The utilities use the Python standard library.

```sh
python -B -m unittest discover -s tests -v
python -B strokemetis_audit.py --help
```

To verify a local bundle, use:

```sh
python -B strokemetis_audit.py verify /path/to/bundle
```

The default input is `MANIFEST_SHA256.json` inside that bundle; override it
with `--manifest`. Its `files` list must contain at least one record, each
with a relative POSIX `path`, an integer `bytes` and a 64-digit hex
`sha256`. The command checks the listed files against the sizes and SHA-256 hashes in the manifest.

To audit one signal pair, save this **synthetic** example as `toy-grid.json`:

```json
{
  "expected_settings": ["setting-a", "setting-b", "setting-c"],
  "threshold": 0.8,
  "rows": [
    {"setting": "setting-a", "status": "eligible", "h4": 0.91},
    {"setting": "setting-b", "status": "capacity_limited"}
  ]
}
```

```sh
python -B strokemetis_audit.py region toy-grid.json
```

Declare the complete grid and threshold before viewing outcomes. Setting IDs
may encode a window, model and prior combination. Supply at most one row per
setting. Use `eligible`, `unmatched`, `capacity_limited` or
`not_evaluable`. Supply an H4 value for rows marked `eligible`. The utility reports the status of each declared setting, including settings absent from the supplied rows.

The stability flag records whether every declared setting is eligible and reaches the selected H4 threshold. Exit code `0` indicates a completed audit, `1` identifies a manifest mismatch, and `2` identifies an invalid input or I/O error.

## ApoA-I-adjusted analysis

The four-exposure analysis examines five fixed HDL-related targets alongside apolipoprotein B (ApoB), triglycerides and apolipoprotein A-I (ApoA-I). Cohort-specific exposure associations were combined with the prespecified stroke outcome for each pairing. Instrument sets were assembled from the significant union, LD clumped and harmonised before analysis. Three working exposure-error covariance settings were considered for each cohort and target.

The analysis records 30 prespecified cohort–target–covariance slots: 26 were estimated and four were excluded by the prespecified covariance-matrix eligibility checks. All 26 target estimates had 95% jackknife intervals that included an odds ratio of 1. One of the 26 fitted slots had a minimum conditional F statistic below 10. Estimates use Q-minimisation and are conditional on the selected working covariance matrix. The analysis describes sensitivity to model assumptions; it does not by itself establish a causal effect independent of the other exposures or a new multiplicity-controlled finding.

The figure and source table in this repository are derived from the frozen aggregate results. Outcome definitions and exposure–outcome sample overlap should be considered when comparing the two pairings. Source GWAS data are subject to their providers' access and reuse conditions and are not included in this repository.

![Four-exposure covariance sensitivity](results/apoa1_four_exposure/ApoA1_four_exposure_sensitivity.png)

The [source table](results/apoa1_four_exposure/four_exposure_30_slots_audit.tsv) includes all 30 slots and their eligibility status. To regenerate the figure, install `numpy`, `pandas` and `matplotlib` and run:

```sh
python results/apoa1_four_exposure/plot_apoa1_four_exposure.py
```

The script writes SVG, PDF and PNG files beside the source table. The SVG retains text elements for editing. A jackknife interval is conditional on its estimated exposure-error covariance; it does not incorporate the uncertainty of estimating that covariance.

## Data and reuse

[Data and method sources](DATA_SOURCES.md) lists the original studies and data providers. Access and reuse follow the terms of each source.

Copyright Fudan University Xu Lab. Contact: shumaoxu@fudan.edu.cn

