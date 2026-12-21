---
description: Heat only, several cities pooled in two stages, case-crossover, gridded exposures, other fitting libraries, figures
---

# Recipes

Each recipe runs on its own with data that ship with dlnmpy.

## Heat only, in the warm season

Keep the warm months and treat each summer as a separate series with `group`, so that no lag reaches from one June back to the previous September.

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
summer = df[df["month"].between(6, 9)].reset_index(drop=True)

fit = dl.dlnm(summer, "death", "temp", lag=7,
              argvar={"fun": "ns", "knots": dl.percentile_knots(summer["temp"], [50, 90])},
              time="date", df_per_year=12, dow="dow", group="year")
fit.rr_at([90, 99], cen=summer["temp"].median()).round(3)
#    percentile    temp     rr    low   high
# 0        90.0  26.667  0.995  0.966  1.024
# 1        99.0  30.278  1.501  1.410  1.597
```

`df_per_year` still counts per 365 days, so 12 gives about 4 df for each four-month summer. Chicago had a severe heatwave in July 1995. Leave that year out and about half of the excess risk at the 99th percentile goes with it.

## Your own reference temperature

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
fit.predict(at=[-10, 0, 30], cen=20).overall().round(3)
fit.attributable(cen=20, seed=1)
```

## How the effect plays out over the lags

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")

pred = fit.predict(at=[-10, 30], cen=21)
pred.slice_var(30).head()                 # RR at 30 °C for each lag
axes = pred.plot("slices", var=[-10, 30])
pred.to_dataframe().to_csv("surface.csv", index=False)
```

## Several cities, two-stage

Fit each city with the same knots, reduce each model to its overall curve, pool the coefficients, and turn the pooled coefficients back into a curve. The pooling is in [mixmetapy](https://github.com/Logic06183/mixmetapy): `pip install "dlnmpy[models,plot,twostage]"`.

```python
import dlnmpy as dl
from mixmetapy import mixmeta

cities = dl.datasets.simulate_cities(n_cities=8, n_days=1500)     # columns: city, time, tmean, y

# the same knots and boundaries everywhere, so that coefficients are comparable
argvar = {"fun": "ns", "knots": [8, 15, 22], "boundary_knots": [-5, 40]}
fits = {}
for city, d in cities.groupby("city"):
    fits[city] = dl.dlnm(d, "y", "tmean", lag=10, argvar=argvar, time="time")

y, S = dl.stack_reduced([f.reduce(cen=18) for f in fits.values()])
pooled = mixmeta(y, S, method="reml")

curve = dl.predict_reduced(fits[1].cb, pooled.coef_vec, pooled.vcov, at=range(0, 31, 5), cen=18)
curve.overall().round(3)
```

If the cities have very different climates, put the knots at percentiles of each city's own temperature. The curves are then pooled on the percentile scale, as in Gasparrini et al. (2015). `examples/two_stage.py` adds meta-regression and city-specific BLUPs.

## Time-stratified case-crossover

Each death is compared with the other days of the same month, year and day of the week. Every row of the design is a person-day with its own exposure history.

```python
import pandas as pd
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
days = df[["date", "year", "month", "dow"]]
# a line list of 500 deaths, one row per person
people = df[["date"]].sample(500, weights=df["death"], replace=True, random_state=1)
people = people.reset_index(drop=True).rename_axis("person").reset_index()

# one row per person and control day
sets = people.merge(days, on="date").merge(days, on=["year", "month", "dow"], suffixes=("_case", ""))
sets["case"] = (sets["date"] == sets["date_case"]).astype(int)

# exposure at lags 0 to 3 for each of those days
history = pd.DataFrame(dl.lag_matrix(df["temp"], range(4)), index=df["date"])
cb = dl.crossbasis(history.loc[sets["date"]].to_numpy(), lag=3,
                   argvar={"fun": "ns", "df": 3}, arglag={"fun": "strata"})

res = dl.fit_clogit(sets["case"], cb.to_dataframe("cb"), groups=sets["person"])
pred = dl.crosspred(cb, res, at=[-10, 0, 30], cen=20, name="cb")
pred.overall().round(2)           # odds ratios
```

Add confounders that vary from day to day as extra columns: `cb.to_dataframe("cb").assign(rhum=...)`.

## From a grid to a daily series

A DLNM takes one exposure value per day and place. With gridded data, average the cells of each place, weighted by the people who live in them. Here `temp` stands in for a gridded product with dimensions day, latitude and longitude, in kelvin.

```python
import numpy as np
import pandas as pd

rng = np.random.default_rng(1)
dates = pd.date_range("2015-01-01", "2017-12-31")
season = 291 + 6 * np.cos(2 * np.pi * dates.dayofyear.to_numpy() / 365.25)
temp = season[:, None, None] + rng.normal(0, 2, (len(dates), 5, 5))    # day, lat, lon
population = rng.integers(0, 5000, (5, 5)).astype(float)               # lat, lon
district = np.repeat([1, 1, 2, 2, 2], 5).reshape(5, 5)                 # lat, lon

series = {}
for d in np.unique(district):
    w = np.where(district == d, population, 0.0)
    series[d] = (temp * w).sum(axis=(1, 2)) / w.sum() - 273.15

tmean = pd.DataFrame(series, index=dates).rename_axis("date")
tmean.columns = [f"district_{d}" for d in tmean.columns]
tmean.round(1).head(3)
```

With xarray the weighted mean is `ds["t2m"].weighted(population).mean(["latitude", "longitude"])`. Three things go wrong often:

- ERA5 is hourly in UTC. Shift it to local time before taking daily means, or the day starts at the wrong hour.
- Cells over the sea or with no people should carry no weight. An unweighted mean over a bounding box is a different exposure.
- Join the health data on the date with `merge`. Pasting columns side by side hides a one-day shift.

Then fit one model per district and pool them as in the two-stage recipe.

## A different kind of model

`crosspred` needs only the coefficients of the cross-basis and their covariance matrix, so the model can come from anywhere (R, Stan, scikit-learn, a mixed model).

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")
beta, V = fit.coef, fit.vcov              # from your own model, in the order of cb.colnames

pred = dl.crosspred(fit.cb, coef=beta, vcov=V, model_link="log", cen=21, at=[30])
pred.overall().round(3)
```

## Compare specifications

```python
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()

def fit_one(spec):
    knots = dl.percentile_knots(df["temp"], spec["percentiles"])
    return dl.dlnm(df, "death", "temp", lag=21, argvar={"fun": "ns", "knots": knots},
                   time="time", dow="dow").model

grid = dl.model_grid([{"percentiles": [10, 75, 90]}, {"percentiles": [25, 50, 75]}], fit_one)
grid[["percentiles", "criterion", "delta"]].round(1)
```

## Colour figures and several panels

```python
import matplotlib.pyplot as plt
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
fit = dl.dlnm(df, "death", "temp", lag=21, time="time", dow="dow")

dl.plot.set_theme("colour")
with dl.plot.style():
    figure, (left, right) = plt.subplots(1, 2, figsize=(9, 3.5))
fit.figure(ax=left, xlab="Temperature (°C)")
dl.plot.plot_attributable(fit.attributable(seed=1), ax=right)
figure.savefig("figure.pdf")
dl.plot.set_theme("journal")              # back to greyscale
```
