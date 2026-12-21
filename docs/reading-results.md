---
description: What the MMT, relative risks and attributable fractions mean, and what to check before trusting them
---

# Reading the results

This page uses the Chicago data from the [quickstart](quickstart.md).

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
```

## The minimum mortality temperature

```python
fit.mmt(seed=1)
# MMTResult(mmt=23.90, 95% CI (22.60, 28.60), percentile=90.6)
```

Mortality is lowest at 23.9 °C, the 91st percentile of daily temperature. Every relative risk below is relative to this value unless you pass `cen=`.

The search runs from the 1st to the 99th percentile. In Chicago the 99th percentile is 28.6 °C, and the interval stops exactly there. That means the data do not say where the minimum ends on the warm side, so report it as such. If the estimate itself sits on a limit, there is no minimum inside the range and the MMT is not a useful reference. Pick one with `cen=`, or revisit the knots.

## The relative risks

```python
fit.rr_at([1, 99]).round(3)
#    percentile    temp     rr    low   high
# 0         1.0 -15.000  1.267  1.182  1.357
# 1        99.0  28.611  1.039  0.976  1.107
```

A day at -15 °C, the 1st percentile, goes with a 27% higher risk of death (95% CI 18% to 36%) than a day at 23.9 °C, added up over that day and the 21 days after it. At the 99th percentile the interval includes 1.

- Percentiles run from 0 to 100, so the 99th is `99`.
- These are cumulative over the whole lag period. For a single lag, use `fit.predict(at=[28.6]).slice_var(28.6)`.
- With a logistic model the column is still called `rr`, and it holds odds ratios.

## The attributable fraction

```python
tab = fit.attributable(seed=1)
tab[["component", "af", "af_low", "af_high"]].round(3)
#        component     af  af_low  af_high
# 0          total  0.082   0.048    0.115
# 1           cold  0.080   0.047    0.112
# 2           heat  0.002  -0.001    0.004
# 3   extreme cold  0.006   0.005    0.008
# 4  moderate cold  0.074   0.043    0.106
# 5  moderate heat  0.000  -0.000    0.001
# 6   extreme heat  0.001  -0.000    0.003
```

`af` is a proportion, so 8.2% of deaths in this series are attributed to temperatures other than the MMT. `an` in the same table is the number of deaths over the whole series, not per year. Extreme means beyond the 2.5th and 97.5th percentiles.

Cold is everything below the reference and heat everything above it. With the MMT as the reference, fractions are normally positive. With another reference (`cen=20`, say) one side can come out below 1 in the relative risks and negative here, because the risk there is lower than at the reference. That is a valid result, so report it with its sign. It is also a net figure: a negative total for heat can hide extreme heat that is harmful, so read it with the extreme and moderate rows and the curve.

Cold and heat do not add up exactly to the total. Under the default backward perspective each day's fraction combines its whole lag history, and those do not add. `dir="forw"` gives components that do.

Most of the cold deaths come from moderate cold: the risk is lower than on the coldest days, but there are many more such days.

## The figure

```python
ax = fit.figure(xlab="Temperature (°C)")
```

![Overall cumulative curve for Chicago](assets/quickstart_curve.png)

The line is the overall cumulative relative risk, the band its 95% interval, and the dashed line the MMT. Percentiles of temperature run along the top, with the distribution of days underneath. Do not read much into the ends of the curve, where there are few days.

`fit.summary_figure()` adds the lag dimension: the surface, the curves at single exposures and the curves at single lags.

## Before you believe it

Refit with other reasonable choices and see whether the answer moves.

```python
import pandas as pd

variants = {
    "main": {},
    "lag 14": {"lag": 14},
    "10 df a year": {"df_per_year": 10},
    "other knots": {"argvar": {"fun": "ns", "knots": dl.percentile_knots(df.temp, [10, 50, 90])}},
}
rows = []
for label, change in variants.items():
    f = dl.dlnm(df, "death", "temp", **{"lag": 21, "time": "time", "dow": "dow", **change})
    cold, heat = f.rr_at([1, 99], cen=21).rr
    rows.append({"model": label, "mmt": f.mmt(seed=1).mmt, "RR at P1": cold, "RR at P99": heat})
pd.DataFrame(rows).round(2)
#           model   mmt  RR at P1  RR at P99
# 0          main  23.9      1.25       1.02
# 1        lag 14  23.1      1.22       1.13
# 2  10 df a year  23.3      1.19       1.07
# 3   other knots  28.6      1.23       0.97
```

Here the cold effect holds up and the heat effect does not. With the last set of knots the MMT lands on the search limit, the warning sign described above. The comparison uses a fixed reference (`cen=21`) so that all four models are measured from the same point.

`fit.qaic()` compares specifications fitted to the same days, where lower is better. Models with different maximum lags drop different numbers of days, so their QAICs are not comparable.

## What to report

State the lag period, the basis and knots for the exposure and the lags, the control for season (df per year) and the other covariates, the reference temperature and how it was chosen, the number of simulations and the seed, and the dlnmpy version (`dl.__version__`). `print(fit.cb.summary())` lists the knots. [How to cite](references.md) has the references.
