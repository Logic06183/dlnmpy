---
description: How closely dlnmpy matches R, function by function and on six published analyses
---

# Validation

This page sets out two kinds of evidence that `dlnmpy` reproduces the R packages it ports.

1. `tools/make_fixtures*.R` run R (`dlnm` 2.4.10, `mgcv`, `mixmeta`, and
   Gasparrini's published `attrdl.R`/`findmin.R`) and write every intermediate
   to `tests/fixtures/` as unit fixtures. The test suite compares against those
   numbers, and `tools/side_by_side.*` runs five complete analyses end to end.
2. A published analysis is reproduced whole, as described in the section below.

The meta-analysis moved to the separate package
[mixmetapy](https://github.com/Logic06183/mixmetapy) in 0.8.0, and its own
evidence moved with it: the 12-location comparison with R's `mixmeta`, and
the conventions that differ from `mvmeta`, are in its `docs/validation.md`.
The two published analyses below stay here because they run both stages.
Their meta-analysis rows are repeated there. The numbers below were produced
before the split and reproduced unchanged after it (18 September 2026).

## Summary

| What | Agreement with R | Where |
|---|---|---|
| Basis and cross-basis matrices (36 basis specs, 12 cross-bases) | 1e-12 | `tests/`, fixtures from `tools/make_fixtures.R` |
| `crosspred` / `crossreduce` fits, standard errors, reduced coefficients | 1e-12 | `tests/` |
| `glm()` coefficients through statsmodels (`fit_glm`) | 1e-14 | `tests/test_model.py` |
| Five complete analyses end to end, 102 quantities (GLM, OLS, logistic, conditional logistic) | better than 1e-8, most 1e-12 | `tools/side_by_side.py` |
| 64 edge cases (negative lags, sub-periods, exposure histories, `bylag`, `group`, explicit knots, `attrdl` variants) | 1e-6 or better, most 1e-12 | audit for 0.6.0, see `CHANGELOG.md` |
| `dlnm()` one-call workflow (single and grouped series), `fit_glm` with an offset and aliased columns, `fit_clogit` with missing rows, `attrdl(group=)` | coefficients 1e-13, intervals 1e-11, AF 1e-15 | audit for 0.7.0, see `CHANGELOG.md` |
| `attrdl.R`, `findmin.R` (attributable risk, MMT) | 1e-8 | `tests/test_attribution.py` |
| `mixmeta` (REML, BLUPs, predictions, Q, I²), in the companion package [mixmetapy](https://github.com/Logic06183/mixmetapy) | 1e-5 on the validation fixture; a few times 1e-5 on `Psi` and BLUPs for other designs, where these flat likelihoods leave R's optimiser short of Python's | `tests/test_mixmeta.py` there; the two-stage pipeline in `tests/test_twostage.py` |
| `mgcv::gam` penalised DLNMs: penalty matrices and the REML/ML criterion | machine precision; coefficients to 1e-10 **at matched smoothing parameters** | `tests/test_penalized.py` |
| the same, end to end (dlnmpy choosing its own smoothing parameters) | scores to 1e-5 relative, but smoothing parameters and coefficients can differ materially (see the [penalised DLNMs](penalized.md) page) | `tests/test_penalized.py` |
| Gasparrini et al. 2015 *Lancet*, England and Wales, 10 regions | 2,545 comparisons, 0 failures; identical MMT percentiles; AF to 4e-5 points | `examples/lancet_2015.py`, `examples/lancet2015_vs_r.py` |
| Gasparrini and Armstrong 2013 *BMC MRM* | 22,771 intermediates, 0 failures; reductions to 1e-13 | `examples/bmcmrm_2013.py`, `examples/bmcmrm2013_vs_r.py` |
| Gasparrini 2014 *Stat Med* (miners cohort, Cox) | 102,224 comparisons, 0 failures | `examples/statmed2014.py` |
| Gasparrini and Leone 2014 *BMC MRM* (attributable risk) | 22,690 comparisons, 0 failures; AF to 1e-13 | `examples/leone2014.py` |
| Vicedo-Cabrera et al. 2019 *Epidemiology* (projections) | 11,060 comparisons, 0 failures; AF to 1e-12 | `examples/vicedo2019.py` |
| Gasparrini et al. 2017 *Biometrics* (penalised) | 66 comparisons at mgcv's smoothing parameters, 0 failures | `examples/biomet2017.py` |
| CHAP-EWARS early-warning model, ported to Python independently by Geir Kjetil Sandve: six cross-bases (two datasets, lags 1-3 and 1-6, grouped by location) | 382,206 values, 0 failures; max difference 3.9e-15 on macOS arm64, 3.1e-14 on Linux x86_64 | `examples/chap_ewars_vs_r.py` |

The tests and scripts named here are in the [repository](https://github.com/Logic06183/dlnmpy). If you find a number that differs from R, open an issue with the R code and the Python code side by side.

## Unit fixtures

`tools/make_fixtures.R` runs the R package on the vignette examples and writes every intermediate object to `tests/fixtures/` as CSV and JSON: 36 basis-function specifications (with and without values outside the fitting range), 12 cross-bases, 12 prediction objects, 7 reductions, the penalty matrices, and R's `pretty()`, `quantile()` and knot helpers. The Python test-suite compares against these numbers with absolute tolerances of 1e-10 to 1e-12.

```
pytest            # 183 tests: 176 run by default, 7 in the slow tier; install the [twostage] extra or 2 of them skip
```

A second, independent check lives in `tools/side_by_side.R` / `tools/side_by_side.py`: five complete analyses are run end to end in both languages, including the model fit, on data and specifications not used for the unit-test fixtures (the `drug` trial with OLS on exposure histories, the `nested` case-control study with conditional logistic regression, a logistic and a quasi-Poisson Chicago model with threshold, polynomial, strata and integer bases, 80% and 90% intervals, exposure-history matrices passed to `at`, and a four-city simulation with known truth). All 98 quantities compared with R agree to better than 1e-8, and most to 1e-12. The other four checks are of the simulated cities against their known truth. The report is printed by `python tools/side_by_side.py` and the test-suite runs it too.

## Points about equivalence with R

- R's `glm` handles rank-deficient designs by dropping aliased columns (reported as `NA`), whereas statsmodels uses a pseudo-inverse and a numerical rank. `fit_glm` reproduces R's behaviour (drops aliased columns using the same criterion as LINPACK's `dqrdc2`, solves the IRLS step by QR, and computes the quasi-likelihood dispersion with R's residual degrees of freedom). This is why the example-1 coefficients agree to 1e-14. Without it they would agree only to 1e-6.
- R's `glm` stops iterating at a looser tolerance (`epsilon = 1e-8`) than `fit_glm` does. With R's default settings, standard errors differ from Python's at about 1e-7. Tightening R's `glm.control(epsilon = 1e-14)` brings the two to 1e-15, so the difference comes from R's convergence criterion and the algorithms themselves agree.
- For conditional logistic regression, statsmodels' default optimiser (BFGS) can stop on a flat likelihood with coefficients 0.02 away from `survival::clogit`, and its covariance is a numerical approximation. `fit_clogit` uses Newton-Raphson and an extrapolated finite-difference Hessian of the analytic score, which matches R to 1e-9.
- The reference level of categorical terms in patsy formulas is the first level in alphabetical order, as in R for character vectors. R factors with explicit levels may differ. This does not affect the cross-basis coefficients.

## Gasparrini et al. (2015) *Lancet*, England & Wales

> Gasparrini A, Guo Y, Hashizume M, et al. Mortality risk attributable to high
> and low ambient temperature: a multicountry observational study.
> *The Lancet* 2015;**386**(9991):369-375.

The author's code and data are public at
[gasparrini/2015_gasparrini_Lancet_Rcodedata](https://github.com/gasparrini/2015_gasparrini_Lancet_Rcodedata).
`examples/lancet_2015.py` is a translation of its five stages, run on the 10
regions of England and Wales, 1993-2006, 5,113 days each, 7,573,716 deaths.
This exercises `crossbasis`, `fit_glm`, `crossreduce`, `mixmeta` (from mixmetapy), BLUPs,
`findmin` and `attrdl` in one pipeline.

### Result

Rerun with `python examples/lancet2015_vs_r.py` against `tests/reference/lancet2015.json`, which `tools/reproduce_lancet2015.R` writes from the authors' code (pinned commit 7c3e03c, R 4.3.3, dlnm 2.4.7, mvmeta 1.0.3, mixmeta 1.2.2). The R draws behind the intervals are recorded with their seed (20150725) and replayed in Python with R's normals and R's eigenvectors.

|                                | dlnmpy                     | R (authors' code, recorded seed) |
|--------------------------------|----------------------------|----------------------------------|
| Minimum-mortality percentile   | **89.5** (median)          | 89.5                             |
| Attributable fraction, total   | **8.94%** (8.40-9.48)      | 8.938% (8.404-9.477)             |
| Attributable fraction, cold    | **8.63%** (8.08-9.19)      | 8.630% (8.082-9.193)             |
| Attributable fraction, heat    | **0.31%** (0.27-0.35)      | 0.308% (0.266-0.348)             |

Earlier versions of this page gave intervals of 8.42-9.43 from an R run whose seed was not recorded. Those intervals cannot be reproduced and have been replaced. `examples/lancet_2015.py` draws its own samples and so differs from R in the second decimal of the intervals by Monte Carlo error.

### Agreement of each stage

Against the authors' code with the first-stage `glm` run to convergence (`glm.control(epsilon = 1e-14)`):

The meta-regression rows depend on the platform in their last digits, because the likelihood is flat and every optimiser stops a little short of its maximum. A run on Linux x86_64 (19 October 2026) gave coefficients 1.1e-05 (1.1e-06 against R at its optimum), Psi 3.0e-06 (1.2e-07), attributable deaths 0.21 (1.4e-05 relative) and fractions 3.1e-05; the table below is from the earlier run. `paper/manuscript.qmd` builds this table from the run that renders it.

| Stage | Quantity | max abs difference |
|---|---|---|
| 1. First stage | reduced coefficients | 1.0e-13 |
| 1. First stage | reduced covariance | 5.2e-12 |
| 2. Meta-regression | log-likelihood | 1.3e-08 (Python higher) |
| 2. Meta-regression | coefficients | 1.5e-05 (3.0e-06 against R run to its optimum) |
| 2. Meta-regression | between-study covariance Psi | 3.5e-06 (3.5e-07 against R run to its optimum) |
| 3. MMT | minimum-mortality percentile | 0 (exact, all regions) |
| 3. MMT | minimum-mortality temperature | 4.3e-14 |
| 4. Attributable | attributable deaths, per region and total | 0.22 deaths (1.5e-05 relative) |
| 4. Attributable | attributable fraction | 3.4e-05 percentage points |

- In the first stage with R's default `epsilon = 1e-8`, as in the published script, the reduced coefficients differ by 4.8e-10 and the covariance by 1.9e-6 relative. (An earlier version of this page said 1e-7.) R's default tolerance acts mainly through the dispersion.
- The meta-regression estimates 30 parameters from 10 studies on a flat likelihood, so R's default stopping rule leaves it about 1e-5 from the optimum. `mvmeta` and `mixmeta` differ from each other by 5.0e-06 at their defaults and agree to 6e-8 when both are run with `reltol = 1e-14` (from an R run whose `mvmeta` results are not stored in `tests/reference/lancet2015.json`, so this figure cannot be rechecked from the repository). Against R at that optimum, Python's coefficients agree to 3.0e-6. (An earlier version of this page said dlnmpy "sits inside the spread of two R implementations". The comparison at the optimum is the right one.)

### Conventions that differ from `mvmeta`

Both are cosmetic, and both will bite a line-by-line translation:

- `mvmeta` and `mixmeta` report REML log-likelihoods that differ by a constant
  (15.85 on this fit). `dlnmpy` follows `mixmeta`.
- The flat coefficient vector and the rows and columns of `vcov()` are
  *predictor-major* in `mixmeta` and in `dlnmpy` (all intercepts, then all
  slopes), and *outcome-major* in `mvmeta`. The `(p, k)` coefficient matrix is
  the same in all three: `mvmeta`'s `$coefficients` matches `MixMeta.coef`.

## Gasparrini & Armstrong (2013) *BMC Medical Research Methodology*

> Gasparrini A, Armstrong B. Reducing and meta-analysing estimates from
> distributed lag non-linear models. *BMC Medical Research Methodology*
> 2013;**13**:1.

The methodological paper behind the two-stage design, with code and data at
[gasparrini/2013_gasparrini_BMCmrm_Rcodedata](https://github.com/gasparrini/2013_gasparrini_BMCmrm_Rcodedata).
`examples/bmcmrm_2013.py` translates it. It uses the same 10 regions as the Lancet example
to answer a different question, so it covers what that one does not: `crossreduce`
in its overall *and* predictor-specific (`type="var"`) forms, three competing
lag specifications (compared by QAIC in the script), random- and fixed-effects pooling,
Cochran's Q and I², meta-regression on latitude, and prediction from pooled
coefficients through a `onebasis`.

### Result

|                                   | dlnmpy                | R, authors' script  |
|-----------------------------------|-----------------------|-----------------------|
| Minimum-mortality temperature     | **17.1 °C**           | 17.1 °C               |
| Pooled RR at 22 °C                | **1.101** (1.079-1.124) | 1.101 (1.079-1.124) |
| Pooled RR at 0 °C                 | **1.309** (1.245-1.376) | 1.309 (1.245-1.376) |
| I², overall / at 22 °C / at 0 °C  | **63.8 / 16.4 / 63.5 %** | 63.8 / 16.4 / 63.5 % |
| QAIC, B-spline lag 0-21           | **402827.3**          | 402827.3              |
| QAIC, constant lag 0-3            | **406212.0**          | 406212.0              |
| QAIC, constant lag 0-21           | **405966.3**          | 405966.3              |

The R column is the authors' public script (updated December 2017), rerun on 24 Sep 2026 with R 4.3.3, dlnm 2.4.7 and mvmeta 1.0.3. The paper itself prints slightly different values from the original 2013 code: RR 1.101 (1.078-1.124) at 22 °C, 1.308 (1.245-1.375) at 0 °C, I² 63.7 / 16.0 / 63.4 %. The paper does not report QAIC. The script computes it.

`python examples/bmcmrm2013_vs_r.py` compares every intermediate against `tests/reference/bmcmrm2013.json`, which `tools/reproduce_bmcmrm2013.R` writes from the authors' code (pinned commit d542c93): the five reductions in all ten regions, the pooled and fixed-effects fits, `Psi`, log-likelihoods, Q, degrees of freedom and p-values, the meta-regression on latitude and its Wald tests, all twelve pooled curves and the QAIC per region. There are 22,771 comparisons and no failures. Against the authors' code run to convergence the reductions agree to 1e-13, their covariances to 2e-11, QAIC totals to 1e-6 and pooled relative risks to 2e-6. Against R's meta-analyses run to their optimum (`reltol = 1e-14`), pooled coefficients agree to 6e-10 and meta-regression coefficients to 3e-7. At its defaults R stops short of the optimum of the 22 °C pooled fit: log-likelihood 168.244063, where R at the tight tolerance gives 168.2440677686 and Python 168.2440677685. (The earlier "67 of 68 quantities" summary is superseded by this script.)

As in the Lancet example, comparing against the published script as written
shows larger differences that are not the port's: R's `glm` defaults to
`epsilon = 1e-8`, and the script uses `mvmeta`, which reports a REML
log-likelihood differing from `mixmeta`'s by a constant that depends on the
dimensions (4.6052 at k=4, 5.7565 at k=5 with an intercept-only model). With
`glm.control(epsilon = 1e-14)` and `mixmeta`, the 16 apparent discrepancies
reduce to the single one above.

### Why the QAIC fix mattered

The authors' script compares its three lag specifications by QAIC, so it is a direct test of
`uncertainty.qaic`, which before 0.4.1 read the log-likelihood from
statsmodels' `results.llf`, which is divided by the dispersion for a quasi family.
Rerunning this comparison with the old implementation:

| model | QAIC (0.4.1+) | QAIC (before) |
|---|---|---|
| B-spline of lag 0-21 (the paper's model) | **402827.3** | 368280.5 |
| constant of lag 0-3 | 406212.0 | **350059.0** |
| constant of lag 0-21 | 405966.3 | 351008.5 |

The old criterion ranked the constant lag 0-3 model first, where the
authors' script, run in R, ranks the B-spline model first. The paper itself
compares the three models graphically and does not report QAIC. Dividing the
fit term by phi rewards the more over-dispersed, and so the more under-fitted,
specification.

## Missing data

Scattered missing values in the exposure and the outcome propagate exactly as
in R: the NaN pattern of the cross-basis is identical, the same rows are
dropped from the fit (3,208 of 5,114 in a test with 200 missing exposures and
100 missing outcomes), and the coefficients agree to 6.9e-15.

## The workflow layer against R (0.7.0)

The layers above `dlnm`'s own functions (`dlnm()`, `fit_glm`, `fit_clogit`, `attrdl(group=)`) were compared against hand-written R on 14 September 2026 (R 4.3.3, `dlnm` 2.4.7, `survival`, `mixmeta` 1.2.2). The scripts are one-off and are not in the repository. The numbers are:

| Comparison | Max abs | Max rel |
|---|---|---|
| `fit_glm(exposure=pop)` with an aliased column vs `glm(offset=log(pop))`: 39 coefficients | 1.1e-13 | 6.3e-13 |
| same, standard errors and dispersion | 9.0e-12, 5.0e-10 | 1.3e-10, 3.4e-10 |
| same, `crosspred` RR and interval bounds on a 51-point grid | 2.1e-14, 1.1e-11 | 1.7e-14, 1.0e-11 |
| `fit_clogit` with NaN rows vs `clogit(na.action)`: coefficient, SE, log-likelihood | 1.0e-13, 2.1e-14, 2.8e-14 | 2.3e-13 |
| `attrdl(group=)` vs `attrdl.R` per group, 3 series: daily AN back and forward, daily AF | 2.7e-14 | 2.8e-13 |
| `dlnm(lag=21, time, dow)` vs `glm(death ~ cb + ns(time) + dow)`: 84 coefficients | 3.9e-13 | 4.8e-10 |
| same, `rr_at([1, 99])` RR and bounds, attributable fraction total/cold/heat | 5.1e-12, 1.1e-15 | 4.5e-12 |
| `dlnm(group=)` on two stacked series vs `glm` with `crossbasis(group=)`, group intercept and block-diagonal `ns(time)`: 86 coefficients | 9.4e-14 | 9.3e-13 |

One quirk of R is worth knowing. `glm.control(epsilon = 1e-14)` also tightens the aliasing tolerance to `epsilon / 1000`, so an exact duplicate column is no longer detected and the fit does not converge. With `epsilon = 1e-10` R flags the alias and the two implementations agree as above.

On a point of definition, the grouped total attributable number is one pooled fraction, `sum(an) / sum(cases)` over rows with a complete lag history, applied to all cases. Summing the per-group totals instead would weight each group by its own ratio of all cases to cases with a complete history. The two differ by a fraction of a percent when the first `lag` days of a series are unusual. Per-group totals are obtained by calling `attrdl` per group.

## Four further published analyses (0.8.4)

Each has an R script in `tools/` that pins the authors' repository, runs their code and writes `tests/reference/<name>.json` with the R and package versions, and a Python translation in `examples/` that compares every quantity and exits non-zero on any failure. Tolerances and every departure from the authors' code are stated at the top of each script.

| Paper | Authors' repository (pinned commit) | Python script | Comparisons | Result |
|---|---|---|---|---|
| Gasparrini (2014) *Stat Med*, uranium miners cohort, Cox models | `2014_gasparrini_StatMed_Rcodedata` (3ae639c) | `statmed2014.py` | 102,224 | 0 failures; coefficients and vcov to 1e-9, predictions within 4.4e-7 of R's SE; about 8 min |
| Gasparrini & Leone (2014) *BMC MRM*, attributable risk | `2014_gasparrini_BMCmrm_Rcodedata` (68a8d44) | `leone2014.py` | 22,690 | 0 failures; fractions to 1e-13 against R run to convergence; intervals from R's draws to 4e-6 relative |
| Vicedo-Cabrera, Sera & Gasparrini (2019) *Epidemiology*, projections | `2019_vicedo-cabrera_Epidem_Rcodedata` (313606c) | `vicedo2019.py` | 11,060 | 0 failures; fractions to 1e-12, intervals to 1e-10 |
| Gasparrini, Scheipl, Armstrong & Kenward (2017) *Biometrics*, penalised DLNMs | `2017_gasparrini_Biomet_Rcodedata` (531c5c8) | `biomet2017.py` | 66 | 0 failures at mgcv's smoothing parameters; dlnmpy's own selection never scored worse than mgcv |

These replace the figures quoted for the same papers in the 0.8.1 and 0.8.2 changelog entries, whose scripts were not committed. The 0.8.1 figure of "197 quantities to 1.8e-10" for the Stat Med paper cannot be traced: against the authors' default `coxph` fits, model 8 differs by 1.6e-6 standard errors, which is R's stopping rule. The R scripts therefore also store each fit refitted to convergence, and the tightest comparisons are against those.

## An independent user's model: CHAP-EWARS

CHAP-EWARS ([chapkit_ewars_model](https://github.com/chap-models/chapkit_ewars_model)) is a cleaned-up version, run on the [Chap](https://github.com/dhis2/chap-core) platform, of the WHO EWARS-csd early-warning model for climate-sensitive disease. Its `predict.R` builds one cross-basis per climate covariate, natural splines on the covariate (two equally spaced knots) and over lags 1 to `nlag` (`min(nlag, round(nlag/2) + 2)` df), lagged within each location, and fits a negative binomial model with R-INLA.

Geir Kjetil Sandve (University of Oslo) ported the whole model to Python in [sandvelab/DevelopPythonVersionOfChapEwars](https://github.com/sandvelab/DevelopPythonVersionOfChapEwars), using dlnmpy for the cross-basis and his own implementation of INLA's Laplace approximation for the fit. The port was written outside this project, by an AI coding agent working under a protocol that records each judgement call, and his repository stores the model frames that an instrumented run of the unmodified `predict.R` handed to `inla()` (dlnm 2.4.10, R-INLA 25.10.19).

`examples/chap_ewars_vs_r.py` downloads four of those frames from commit `bac9387`, checks their SHA-256, rebuilds the six distinct cross-bases with dlnmpy and compares them with R's columns.

| Dataset | Covariate | Lags | Rows x columns | Max \|diff\|, macOS arm64 | Max \|diff\|, Linux x86_64 |
|---|---|---|---|---|---|
| EWARS monthly example, 23 locations | rainfall | 1-3 | 4,416 x 9 | 4.4e-16 | 3.3e-16 |
| | mean temperature | 1-3 | 4,416 x 9 | 3.3e-16 | 3.3e-16 |
| | mean temperature | 1-6 | 4,416 x 15 | 5.6e-16 | 5.6e-16 |
| Nicaragua weekly, 10 locations | rainfall | 1-3 | 7,310 x 9 | 3.9e-15 | 3.9e-15 |
| | mean temperature | 1-3 | 7,310 x 9 | 3.3e-16 | 2.3e-14 |
| | mean temperature | 1-6 | 7,310 x 15 | 5.6e-16 | 3.1e-14 |

The largest difference is 3.9e-15 on macOS arm64 and 3.1e-14 on Linux x86_64. The inputs are the same, checked by SHA-256, so the gap is floating-point rounding on the two platforms.

Column names and the missing-value pattern (the first `nlag` rows of each location) match exactly. The R side is read back from CSV, so the differences include rounding of R's doubles in the text file. Sandve's own comparison, made in memory, found at most 4.4e-16. In his comparisons the full Python model reproduced the R model as closely as repeated R fits reproduced each other, in the posterior, the predictive samples and Chap's backtest CRPS. That fitting engine is his work and not part of dlnmpy.
