# dlnmpy

[![PyPI](https://img.shields.io/pypi/v/dlnmpy.svg)](https://pypi.org/project/dlnmpy/)
[![paper](https://img.shields.io/badge/paper-10.68365%2Fjrepstat.2026.21-blue)](https://doi.org/10.68365/jrepstat.2026.21)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22876735.svg)](https://doi.org/10.5281/zenodo.22876735)
![python](https://img.shields.io/badge/python-3.9%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)
![licence](https://img.shields.io/badge/licence-GPL--2.0--or--later-green)

dlnmpy fits distributed lag non-linear models (DLNMs) in Python. It is a port of the R package [`dlnm`](https://github.com/gasparrini/dlnm) by Antonio Gasparrini and Ben Armstrong, checked number for number against R. It adds the parts of a temperature-mortality analysis that R leaves to separate scripts: the minimum mortality temperature, attributable fractions, two-stage designs and the figures.

The method is theirs, and this repository makes it usable from Python. dlnmpy is not affiliated with the authors of `dlnm`.

**Documentation: <https://logic06183.github.io/dlnmpy/>**

## Install

```bash
pip install "dlnmpy[models,plot]"
```

Python 3.9 or later. `models` adds statsmodels, which fits the regression, and `plot` adds matplotlib. Without them the core needs only numpy, scipy and pandas. Add `twostage` to pool several cities. Nothing from R is needed, and the example data ship with the package.

## Quick start

```python
import dlnmpy as dl

chicago = dl.datasets.chicago_nmmaps()        # daily deaths and temperature, 1987 to 2000

fit = dl.dlnm(chicago, outcome="death", exposure="temp", lag=21,
              time="time", df_per_year=7, dow="dow")

fit.mmt(seed=1)              # minimum mortality temperature, with its interval
# MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)

fit.rr_at([1, 99]).round(3)  # relative risk at the 1st and 99th percentiles
#    percentile    temp     rr    low   high
# 0         1.0 -15.000  1.267  1.182  1.357
# 1        99.0  28.611  1.039  0.976  1.107

fit.attributable(seed=1)     # deaths attributable to cold and heat
fit.figure(xlab="Temperature (°C)")
```

![Overall cumulative exposure-response curve](https://raw.githubusercontent.com/Logic06183/dlnmpy/main/docs/assets/overall_risk_colour.png)

`dlnm()` builds the cross-basis, adds a spline for season and the day of the week, and fits a quasi-Poisson model. With your own data, `time` can be a date column: see [Using your own data](https://logic06183.github.io/dlnmpy/your-data/).

## Step by step, as in R

Every step is also available on its own, under the name it has in R.

```python
import dlnmpy as dl

chicago = dl.datasets.chicago_nmmaps()

cb = dl.crossbasis(chicago.temp, lag=21,
                   argvar={"fun": "ns", "df": 4}, arglag={"fun": "ns", "df": 4})
season = dl.onebasis(chicago.time, "ns", df=7 * 14)

X = dl.design_matrix(chicago, ("cb", cb), ("season", season), intercept=False)
model = dl.fit_glm("death ~ " + " + ".join(X.columns) + " + C(dow)", chicago.join(X))

pred = dl.crosspred(cb, model, cen=21, by=1, name="cb")
pred.plot("overall", xlab="Temperature", ylab="RR")
pred.plot("slices", var=[-20, 33], lag=[0, 5])
red = dl.crossreduce(cb, model, cen=21, name="cb")       # for a meta-analysis
```

`crosspred` needs only the coefficients and their covariance matrix, so the model can come from any library.

## Where to go next

| If you want to | Read |
|---|---|
| Run it on your own CSV | [Using your own data](https://logic06183.github.io/dlnmpy/your-data/) |
| Know what the numbers mean and what to check | [Reading the results](https://logic06183.github.io/dlnmpy/reading-results/) |
| Do heat only, several cities, case-crossover or gridded exposures | [Recipes](https://logic06183.github.io/dlnmpy/recipes/) |
| Translate R code | [Coming from R](https://logic06183.github.io/dlnmpy/coming-from-r/) |
| Make sense of an error | [Troubleshooting](https://logic06183.github.io/dlnmpy/troubleshooting/) |
| Look up a function | [API reference](https://logic06183.github.io/dlnmpy/api/) |

**Working with an AI assistant?** Give it [llms-full.txt](https://logic06183.github.io/dlnmpy/llms-full.txt), the guides and API reference in one file. Coding agents working in this repository should read [AGENTS.md](https://github.com/Logic06183/dlnmpy/blob/main/AGENTS.md).

## Does it give the same answer as R?

Yes, to the precision below. Every number comes from the test suite or from a script you can run yourself.

| What | Agreement with R |
|---|---|
| Bases, predictions and reductions (36 basis specs, 12 cross-bases) | 1e-12 |
| Five complete analyses, 102 quantities (GLM, OLS, logistic, conditional logistic) | better than 1e-8, most 1e-12 |
| Attributable risk and MMT (`attrdl.R`, `findmin.R`) | 1e-8 |
| Gasparrini et al. 2015 *Lancet*, England and Wales | identical MMT percentiles, attributable fractions to 4e-5 points |
| Five more published analyses, from their authors' code | every comparison within tolerance |

One limit to know about: `fit_pgam` reproduces `mgcv` at given smoothing parameters, and its own choice of them can differ. The [validation page](https://logic06183.github.io/dlnmpy/validation/) has the full table, and [the defect ledger](https://logic06183.github.io/dlnmpy/defects/) lists every error found so far.

If you find a number that differs from R, please [open an issue](https://github.com/Logic06183/dlnmpy/issues) with both scripts. That is the most useful contribution this project can get.

## Status

Alpha. The numerical results are pinned by fixtures generated from R. The API of `dlnm()` and the plotting functions is newer and may still change. There is no CI badge because the tests are run locally, on every supported Python version, before each release. [CONTRIBUTING.md](https://github.com/Logic06183/dlnmpy/blob/main/CONTRIBUTING.md) has the setup, the layout of the code and the roadmap. Meta-analysis is in the companion package [mixmetapy](https://github.com/Logic06183/mixmetapy), as it is in R.

## How to cite

> Parker C, Sandve GK. dlnmpy: distributed lag non-linear models in Python, checked against R and against the authors' published code. *Journal of Reproducible Statistics* 2026;1:21. doi:[10.68365/jrepstat.2026.21](https://doi.org/10.68365/jrepstat.2026.21)

Please also cite the methods papers, starting with Gasparrini, Armstrong and Kenward (2010) and Gasparrini (2011). [How to cite](https://logic06183.github.io/dlnmpy/references/) has the BibTeX and says which paper goes with which function. [REPRODUCE.md](https://github.com/Logic06183/dlnmpy/blob/main/REPRODUCE.md) explains how to rerun the paper.

## Licence

GPL-2.0-or-later. This is a derived work of the R package `dlnm` (GPL >= 2) and of R's `splines` and `base` packages (GPL >= 2), whose algorithms it reproduces. The `chicagoNMMAPS` data are redistributed from the `dlnm` package.
