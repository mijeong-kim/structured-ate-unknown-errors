# Selected results for the Statistical Papers revision

This lightweight, output-only bundle accompanies *Structured Semiparametric
Estimation of Average Treatment Effects with Treatment-Specific Non-Gaussian
Error Distributions*. It contains the final simulation summaries, application
estimates, manuscript table fragments, diagnostic figures, and numerical audits.
The applications are ACTG175 and maternal smoking / infant birthweight.

## What is retained

- Main simulation summaries for all 7 original cells and all reported methods.
- Expanded summaries for all 21 additional cells and all reported methods.
- Convergence, failure-aware, conditional sensitivity, interval-calibration,
  realized-arm-size, and targeted-score diagnostics.
- ACTG175 raw/log-CD4 and birthweight aggregate estimates and sensitivity results.
- The final main/supplementary result tables and empirical diagnostic figures.

Selection is by file role, not by effect size, interval width, convergence status,
or whether a result favors the proposed method. No rows are removed from the
included summaries. Each simulation cell retains the record of 1,000 attempted
datasets; unsuccessful results remain represented in the aggregate diagnostics.

## What is not included

Replication-level simulation records, per-dataset provenance, historical raw
simulation inputs, fitted objects, checkpoints, and logs are not needed for
browsing the final results. `OMITTED_FILES.tsv` lists the large numerical files
omitted from the already-curated complete release. The original working tree has
additional caches that were never part of that public release.

No participant-level empirical data, individual residual files, manuscript
drafts, or reviewer correspondence are included.

## Upload and reproduction

Merge `results/` and `sim/` into the matching **revision code directory**, keeping
their relative paths. Do not replace the original-submission results directory.
These are partial folders: merge them rather than deleting an existing folder
first. This document has a distinct name to avoid replacing the code README.

This bundle is **not a standalone replication package**. Full numerical
recalculation, `verify_results.R`, and `replay_simulation.R` require the omitted
records. For that purpose use the separate complete archive,
`structured-ate-sp-revision-1.zip`, which can be attached as a GitHub Release asset.
The complete archive retains the R code and all replication-level records,
including finite nonconverged results. A release URL should be added when it is
actually published; this document does not claim it is already online.

To verify the selected files after download, run from this directory:

```sh
shasum -a 256 -c FILES.sha256
```

These hashes verify file integrity, not a fresh recomputation of the estimates.
