# Prepared inference

LP-DiD caches unit-period lookups, outcome differences, and covariate lags.
Every reassignment recomputes clean controls, nuisance regressions, and pooled
weights. Internal coefficient-only evaluation skips score and variance assembly.
Genuine panel units and existing native weighting definitions are unchanged.

`prepare_lpdid()` builds immutable inputs for one sample and configuration.
`evaluate_lpdid()` accepts a cohort-preserving assignment and optional whole
cluster omissions. Build a new object if outcomes, covariates, sample, or options
change. Existing `fit()` calls remain compatible and use the same prepared
calculations for repeated inference. Every original cluster deletion remains
required; support and aggregation weights may change when an ATT is still estimable.

`tests/prepared.R` compares every deletion and reassignment with fresh estimation,
including missing cells, unequal weights where supported, and numerical edge cases.
