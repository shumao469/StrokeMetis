# Particle composition analysis

The modules examine genetic association patterns for lipoprotein composition and particle concentrations.

- particle_geometry.py compares target association variation after adjustment for ApoB, triglycerides and subclass particle concentration.
- covariance_bounds.py evaluates covariance compatibility and conditional strength across specified correlation ranges.
- covariance_omission.py assesses sensitivity to chromosome omission.
- regional_profile.py compares regional association profiles for candidate traits and particle concentrations.
- load/particle_load_attribution.py provides the particle-load analysis components.

The analyses require authorised GWAS inputs, local study modules and the dependencies described in the source files. Configure the input and output paths for your environment. Regional profile comparisons and covariance diagnostics support interpretation of the genetic analyses.
