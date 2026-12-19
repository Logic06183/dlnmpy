# Quickstart

From `pip install` to a heat-mortality curve in about ten lines.

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Logic06183/dlnmpy/blob/main/examples/quickstart.ipynb)

## Install

```bash
pip install "dlnmpy[models,plot]"
```

The core needs only numpy, scipy and pandas. The `models` extra adds statsmodels for model fitting and `plot` adds matplotlib for the figures. Python 3.9 or later.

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
fit.mmt()
# MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)

fit.rr_at([1, 99])
#    percentile    temp     rr    low   high
# 0         1.0 -15.000  1.267  1.182  1.357
# 1        99.0  28.611  1.039  0.976  1.107

fit.attributable()
# attributable numbers and fractions with 95% intervals for
# total, cold, heat, extreme cold, moderate cold, moderate heat, extreme heat
```

The intervals for the MMT and the attributable fractions come from Monte Carlo simulation of the coefficients. Pass `seed=` to fix them.

## Next steps

- Choose your own bases with `argvar` and `arglag`, as in the [API reference for `dlnm`](api/workflow.md).
- Build each step yourself (cross-basis, model, prediction) as in R: see [Coming from R](coming-from-r.md).
- Pool several cities with a [two-stage design](api/twostage.md).
- The `examples/` folder in the repository reproduces the R vignette and six published analyses.
