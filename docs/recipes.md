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
ax = fit.figure(cen=20)                   # the dashed line and the colours split at 20 °C
```

If 20 °C is not the minimum, some relative risks are below 1 and an attributable fraction can be negative. See [Reading the results](reading-results.md#the-attributable-fraction).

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

# the same knots and boundaries everywhere, so that coefficients are comparable;
# the boundaries should cover the range of every city
argvar = {"fun": "ns", "knots": [8, 15, 22], "boundary_knots": [-5, 40]}
fits = {}
for city, d in cities.groupby("city"):
    fits[city] = dl.dlnm(d, "y", "tmean", lag=10, argvar=argvar, time="time")

y, S = dl.stack_reduced([f.reduce(cen=18) for f in fits.values()])
pooled = mixmeta(y, S, method="reml")

any_city = next(iter(fits.values()))      # the bases are the same in every city
curve = dl.predict_reduced(any_city.cb, pooled.coef_vec, pooled.vcov, at=range(0, 31, 5), cen=18)
curve.overall().round(3)
pooled.qtest()["I2"][0]                   # I2 in per cent: overall first, then per coefficient
```

With real data, prepare each city as in [Using your own data](your-data.md): sort by date, fill the missing days, and pass `time="date"`.

If the cities have very different climates, put the knots at percentiles of each city's own temperature. The curves are then pooled on the percentile scale, as in Gasparrini et al. (2015), and the pooled coefficients no longer belong to the temperatures of any one city. Predict from a basis built on the average percentiles across the cities:

```python
import numpy as np

# the default knots are at the 10th, 75th and 90th percentiles of each city
fits = [dl.dlnm(d, "y", "tmean", lag=10, time="time") for _, d in cities.groupby("city")]
y, S = dl.stack_reduced([f.reduce(cen=18) for f in fits])
pooled = mixmeta(y, S, method="reml")

average = np.mean([f.quantile([0, 10, 75, 90, 100]) for f in fits], axis=0)
basis = dl.onebasis(average, "ns", knots=average[1:4], boundary_knots=average[[0, 4]])
dl.predict_reduced(basis, pooled.coef_vec, pooled.vcov, at=[5, 28], cen=18).overall().round(3)
```

`examples/two_stage.py` adds meta-regression and city-specific BLUPs.

## Time-stratified case-crossover

Each death is compared with the other days of the same month, year and day of the week. You need two tables: one row per death with its date, and one row per day with the exposure. Every row of the design is a person-day with its own exposure history.

```python
import pandas as pd
import dlnmpy as dl

df = dl.datasets.chicago_nmmaps()
weather = df[["date", "temp"]]            # one row per day, sorted, no missing days
deaths = df[["date"]].sample(500, weights=df["death"], replace=True, random_state=1)
deaths = deaths.reset_index(drop=True).rename_axis("person").reset_index()     # person, date

# control days share the year, month and day of the week
def stratum(d):
    return d.dt.strftime("%Y-%m-") + d.dt.day_name()

days = pd.DataFrame({"day": weather["date"], "stratum": stratum(weather["date"])})
deaths["stratum"] = stratum(deaths["date"])
sets = deaths.merge(days, on="stratum")
sets["case"] = (sets["day"] == sets["date"]).astype(int)

assert (sets.groupby("person")["case"].sum() == 1).all()      # each death has its own day
sets["person"].nunique()                  # deaths kept: those outside the weather record are lost

# exposure at lags 0 to 3 for each of those days
history = pd.DataFrame(dl.lag_matrix(weather["temp"], range(4)), index=weather["date"])
Q = history.loc[sets["day"]].to_numpy()

cb = dl.crossbasis(Q, lag=3, argvar={"fun": "ns", "df": 3}, arglag={"fun": "strata"})
res = dl.fit_clogit(sets["case"], cb.to_dataframe("cb"), groups=sets["person"])
dl.crosspred(cb, res, at=[-10, 0, 30], cen=20, name="cb").overall().round(2)    # odds ratios
```

For one odds ratio per 10 °C over lags 0 to 3, make both dimensions linear and constant, and predict at 10 with a reference of 0:

```python
cb = dl.crossbasis(Q, lag=3, argvar={"fun": "lin"}, arglag={"fun": "strata"})
res = dl.fit_clogit(sets["case"], cb.to_dataframe("cb"), groups=sets["person"])
dl.crosspred(cb, res, at=[10], cen=0, name="cb").overall().round(3)
```

This is the effect of 10 °C more on all four days, the same number as a model of the four-day mean gives. The coefficient itself is per lag, a quarter of that on the log scale.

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
