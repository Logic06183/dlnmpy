---
description: From pip install to a temperature-mortality curve in about ten lines
---

# Quickstart

From `pip install` to a heat-mortality curve in about ten lines.

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Logic06183/dlnmpy/blob/main/examples/quickstart.ipynb)

## Install

```bash
pip install "dlnmpy[models,plot]"
```

The core needs only numpy, scipy and pandas. The `models` extra adds statsmodels for model fitting and `plot` adds matplotlib for the figures. Python 3.9 or later.

Add `twostage` for several cities. For the development version, use `pip install git+https://github.com/Logic06183/dlnmpy.git`. With conda, `environment.yml` in the repository creates an environment: `conda env create -f environment.yml`.

## Load the data

The Chicago NMMAPS data from the R package ship with dlnmpy: daily deaths and temperature (°C) for Chicago, 1987 to 2000.

```python
import dlnmpy as dl

chicago = dl.datasets.chicago_nmmaps()
chicago[["date", "death", "temp", "dow"]].head()
```

## Fit the model

One call builds the cross-basis for temperature over lags 0 to 21, adds a seasonal spline with 7 df per year and day of the week, and fits a quasi-Poisson model.

```python
fit = dl.dlnm(chicago, outcome="death", exposure="temp", lag=21,
              time="time", df_per_year=7, dow="dow")
```

With no `argvar` or `arglag` given, dlnmpy uses the usual defaults from the literature: a natural cubic spline of temperature with knots at the 10th, 75th and 90th percentiles, and a natural cubic spline of the lags with knots equally spaced on the log scale.

## Plot the curve

```python
fit.figure(xlab="Temperature (°C)")
```

![Overall cumulative exposure-response curve for temperature and mortality in Chicago](assets/quickstart_curve.png)

The figure shows the relative risk of death over lags 0 to 21, relative to the minimum mortality temperature (the dashed line), with the cold side in light grey and the heat side in dark grey. The percentiles of temperature run along the top and the distribution of daily temperature sits underneath.

## Get the numbers

```python
fit.mmt(seed=1)
# MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)

fit.rr_at([1, 99]).round(3)
#    percentile    temp     rr    low   high
# 0         1.0 -15.000  1.267  1.182  1.357
# 1        99.0  28.611  1.039  0.976  1.107

# deaths attributable to cold, heat and their extreme and moderate parts
fit.attributable(seed=1)[["component", "an", "af"]].round(3)
#        component         an     af
# 0          total  48340.813  0.082
# 1           cold  47362.024  0.080
# 2           heat    993.621  0.002
# 3   extreme cold   3706.318  0.006
# 4  moderate cold  43816.310  0.074
# 5  moderate heat    185.205  0.000
# 6   extreme heat    811.955  0.001
```

The intervals for the MMT and the attributable fractions come from Monte Carlo simulation of the coefficients. Pass `seed=` to fix them.

## Next steps

- [Reading the results](reading-results.md): what these numbers mean and what to check.
- [Using your own data](your-data.md): from a CSV to this point.
- [Recipes](recipes.md): heat only, several cities, case-crossover, gridded exposures.
- The [`examples/`](https://github.com/Logic06183/dlnmpy/tree/main/examples) folder reproduces the R vignette and six published analyses.
- [Coming from R](coming-from-r.md): each step on its own, next to the R code.
